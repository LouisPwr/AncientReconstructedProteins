#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Comments and docstrings: American spelling.
# Optional: stamps the revised counts on the Figure 1 artwork of the first version (see fig1_config.json).
# Logic unchanged.
"""Revise Figure 1 (workflow overview) by editing the original raster artwork.

Every text string, color, coordinate and size is read from a JSON config
(default: fig1_config.json next to this script).  The original PNG is only
read, never written.

    nice -n 19 python3 make_fig1.py [fig1_config.json]

Coordinates are pixels in the original 5152 x 3410 canvas, (0,0) = top-left.
Text positions are given as *baselines* (PIL anchor "ls"/"ms"/"rs").

Operations (the "edits" list in the JSON, applied in order):
  fill        cover a rectangle with a solid color (to erase old text/artwork)
  copy        copy a rectangle of the ORIGINAL image to a new position
  text        one or more lines of text (explicit lines, no wrapping)
  vtext       one line of text rotated by 90 degrees (reads upward); x = baseline, y = center
  annotation  count/threshold note: "|"-separated segments packed onto lines
              (joined with the configured separator) and word-wrapped to a width
  rect        outlined rectangle (panel frame), optional fill
  hline       horizontal line (panel footer divider)
  bullets     bulleted list with word wrapping
  reads       read-pileup illustration (stacked read bars, consensus bar,
              highlighted column where reads carry a different base)
Any string may contain {placeholders} that are filled from "values".
"""
import json
import os
import string
import sys

from PIL import Image, ImageDraw, ImageFont

HERE = os.path.dirname(os.path.abspath(__file__))


class _Safe(dict):
    def __missing__(self, key):
        return "{" + key + "}"


class Fig:
    def __init__(self, cfg):
        self.cfg = cfg
        self.values = _Safe({k: str(v) for k, v in cfg.get("values", {}).items()})
        self.colors = cfg.get("colors", {})
        f = cfg["fonts"]
        self.font_paths = {k: v for k, v in f.items() if k not in ("fallback_chars", "fallback_scale", "fallback_dy")}
        self.fallback_chars = set(f.get("fallback_chars", ""))
        self.fallback_scale = float(f.get("fallback_scale", 1.0))
        self.fallback_dy = float(f.get("fallback_dy", 0.0))
        self._fonts = {}
        self.orig = Image.open(cfg["input"]).convert("RGB")
        self.dpi = self.orig.info.get("dpi")
        self.im = self.orig.copy()
        self.draw = ImageDraw.Draw(self.im)
        self.log = []

    # ---------------------------------------------------------------- helpers
    def col(self, c):
        if isinstance(c, (list, tuple)):
            return tuple(int(v) for v in c)
        return self.colors.get(c, c)

    def font(self, name, size):
        key = (name, int(round(size)))
        if key not in self._fonts:
            self._fonts[key] = ImageFont.truetype(self.font_paths[name], key[1])
        return self._fonts[key]

    def fmt(self, s):
        return string.Formatter().vformat(s, (), self.values)

    def _runs(self, text, fname, size):
        """Split text into (substring, font, dy) runs; glyphs missing from the
        main font (fallback_chars) are drawn with the fallback font."""
        runs, cur, cur_fb = [], "", None
        for ch in text:
            fb = ch in self.fallback_chars
            if cur and fb != cur_fb:
                runs.append((cur, cur_fb))
                cur = ""
            cur += ch
            cur_fb = fb
        if cur:
            runs.append((cur, cur_fb))
        out = []
        for s, fb in runs:
            if fb:
                out.append((s, self.font("fallback", size * self.fallback_scale), self.fallback_dy * size))
            else:
                out.append((s, self.font(fname, size), 0.0))
        return out

    def width(self, text, fname, size):
        text = text.replace("\u00a0", " ")
        return sum(f.getlength(s) for s, f, _ in self._runs(text, fname, size))

    def line(self, x, baseline, text, fname, size, color, align="left"):
        text = text.replace("\u00a0", " ")
        w = self.width(text, fname, size)
        if align == "center":
            x = x - w / 2.0
        elif align == "right":
            x = x - w
        x0 = x
        for s, f, dy in self._runs(text, fname, size):
            self.draw.text((x, baseline + dy), s, font=f, fill=self.col(color), anchor="ls")
            x += f.getlength(s)
        f = self.font(fname, size)
        asc, desc = f.getmetrics()
        return (int(x0), int(baseline - asc), int(round(x)), int(baseline + desc))

    def wrap(self, text, fname, size, max_w, balance=False):
        """Greedy word wrap.  With balance=True the width is shrunk to the
        smallest value that still gives the same number of lines, which avoids
        a single orphaned word on the last line.  Non-breaking spaces (U+00A0)
        keep words together."""
        lines = self._greedy(text, fname, size, max_w)
        if balance and len(lines) > 1:
            lo, hi = 1, int(max_w)
            while lo < hi:
                mid = (lo + hi) // 2
                if len(self._greedy(text, fname, size, mid)) <= len(lines):
                    hi = mid
                else:
                    lo = mid + 1
            lines = self._greedy(text, fname, size, hi)
        return lines

    def _greedy(self, text, fname, size, max_w):
        words, lines, cur = text.split(" "), [], ""
        for w in words:
            trial = w if not cur else cur + " " + w
            if cur and self.width(trial, fname, size) > max_w:
                lines.append(cur)
                cur = w
            else:
                cur = trial
        if cur:
            lines.append(cur)
        return lines

    def _bbox_union(self, boxes):
        boxes = [b for b in boxes if b]
        if not boxes:
            return None
        return [min(b[0] for b in boxes), min(b[1] for b in boxes), max(b[2] for b in boxes), max(b[3] for b in boxes)]

    # ------------------------------------------------------------- operations
    def op_fill(self, e):
        x0, y0, x1, y1 = e["box"]
        self.draw.rectangle([x0, y0, x1 - 1, y1 - 1], fill=self.col(e.get("color", "bg")))
        return e["box"]

    def op_copy(self, e):
        x0, y0, x1, y1 = e["src"]
        patch = self.orig.crop((x0, y0, x1, y1))
        dx, dy = e["dst"]
        self.im.paste(patch, (dx, dy))
        return [dx, dy, dx + x1 - x0, dy + y1 - y0]

    def op_text(self, e):
        lines = e["lines"] if "lines" in e else [e["text"]]
        size = e["size"]
        fname = e.get("font", "regular")
        pitch = e.get("line_pitch", 0)
        boxes = []
        for i, t in enumerate(lines):
            boxes.append(self.line(e["x"], e["baseline"] + i * pitch, self.fmt(t), fname, size,
                                   e.get("color", "text"), e.get("align", "left")))
        return self._bbox_union(boxes)

    def op_vtext(self, e):
        f = self.font(e.get("font", "regular"), e["size"])
        text = self.fmt(e["text"])
        asc, desc = f.getmetrics()
        w = int(round(f.getlength(text)))
        tile = Image.new("RGB", (w, asc + desc), self.col("bg"))
        ImageDraw.Draw(tile).text((0, asc), text, font=f, fill=self.col(e.get("color", "text")), anchor="ls")
        tile = tile.rotate(90, expand=True)
        x0, y0 = int(e["x"] - asc), int(round(e["y"] - w / 2.0))
        self.im.paste(tile, (x0, y0))
        return [x0, y0, x0 + tile.width, y0 + tile.height]

    def op_annotation(self, e):
        st = dict(self.cfg["annotation_style"])
        st.update({k: v for k, v in e.items() if k in st})
        size, pitch, fname = st["size"], st["line_pitch"], st.get("font", "regular")
        sep = st.get("separator", " | ")
        x0, x1 = e["x_range"]
        max_w = x1 - x0
        segs = [s.strip() for s in self.fmt(e["text"]).split("|")]
        per_line = e.get("one_segment_per_line", st.get("one_segment_per_line", False))

        balance = e.get("balance", st.get("balance", True))
        # Segments ("|"-separated) are kept whole and packed onto a line
        # (joined by the separator) while they fit; a segment that is too long
        # for one line starts a new line and is word-wrapped (balanced), and
        # the next segment then starts on a fresh line again.
        lines, cur = [], ""
        for s in segs:
            if per_line and cur:
                lines.append(cur)
                cur = ""
            trial = s if not cur else cur + sep + s
            if self.width(trial, fname, size) <= max_w:
                cur = trial
                continue
            if cur:
                lines.append(cur)
                cur = ""
            if self.width(s, fname, size) <= max_w:
                cur = s
            else:
                lines.extend(self.wrap(s, fname, size, max_w, balance=balance))
        if cur:
            lines.append(cur)
        align = e.get("align", st.get("align", "left"))
        x = {"left": x0, "center": (x0 + x1) / 2.0, "right": x1}[align]
        boxes = []
        for i, t in enumerate(lines):
            b = self.line(x, e["baseline"] + i * pitch, t, fname, size, st["color"], align)
            if b[2] - b[0] > max_w + 1:
                print("WARNING: annotation line wider than its box: %r" % t, file=sys.stderr)
            boxes.append(b)
        bb = self._bbox_union(boxes)
        if "max_bottom" in e and bb[3] > e["max_bottom"]:
            print("WARNING: annotation '%s' extends to y=%d (> max_bottom %d)" % (e.get("name", ""), bb[3], e["max_bottom"]),
                  file=sys.stderr)
        return bb

    def _hseg(self, x0, x1, y, w, c, dash):
        # horizontal bar [x0, x1) x [y, y+w); dashed if dash = [on, off] (pixels)
        if not dash:
            self.draw.rectangle([x0, y, x1 - 1, y + w - 1], fill=c)
            return
        on, off = dash
        x = x0
        while x < x1:
            self.draw.rectangle([x, y, min(x + on, x1) - 1, y + w - 1], fill=c)
            x += on + off

    def _vseg(self, y0, y1, x, w, c, dash):
        if not dash:
            self.draw.rectangle([x, y0, x + w - 1, y1 - 1], fill=c)
            return
        on, off = dash
        y = y0
        while y < y1:
            self.draw.rectangle([x, y, x + w - 1, min(y + on, y1) - 1], fill=c)
            y += on + off

    def op_rect(self, e):
        # optional "dash": [on, off] draws a dashed outline (session 2: panel I, recommended step)
        x0, y0, x1, y1 = e["box"]
        if e.get("fill"):
            self.draw.rectangle([x0, y0, x1 - 1, y1 - 1], fill=self.col(e["fill"]))
        w = e.get("width", 3)
        c = self.col(e.get("color", "text"))
        dash = e.get("dash")
        self._hseg(x0, x1, y0, w, c, dash)
        self._hseg(x0, x1, y1 - w, w, c, dash)
        self._vseg(y0, y1, x0, w, c, dash)
        self._vseg(y0, y1, x1 - w, w, c, dash)
        return e["box"]

    def op_hline(self, e):
        x0, x1 = e["x_range"]
        y, w = e["y"], e.get("width", 3)
        self._hseg(x0, x1, y, w, self.col(e.get("color", "text")), e.get("dash"))
        return [x0, y, x1, y + w]

    def op_bullets(self, e):
        size, fname = e["size"], e.get("font", "regular")
        bullet = e.get("bullet", "•")
        indent = e["indent"]
        max_w = e["max_width"] - indent
        y = e["baseline"]
        boxes = []
        for item in e["items"]:
            lines = self.wrap(self.fmt(item), fname, size, max_w, balance=e.get("balance", True))
            boxes.append(self.line(e["x"], y, bullet, fname, size, e.get("color", "text")))
            for t in lines:
                boxes.append(self.line(e["x"] + indent, y, t, fname, size, e.get("color", "text")))
                y += e["line_pitch"]
            y += e["item_gap"]
        return self._bbox_union(boxes)

    def op_reads(self, e):
        d = self.draw
        x0, y0 = e["origin"]
        h, pitch = e["read_height"], e["row_pitch"]
        col = self.col(e["read_color"])
        hx0, hx1 = e["highlight_x"]  # relative to origin
        hcol = self.col(e["highlight_color"])
        n_rows = len(e["rows"])
        cons_y = y0 + n_rows * pitch + e["consensus_gap"]
        ch = e["consensus_height"]
        cx0, cx1 = e["consensus_x"]
        # translucent band behind the column
        pad = e["highlight_pad"]
        band = [x0 + hx0 - pad, y0 - pad, x0 + hx1 + pad, cons_y + ch + pad]
        if e.get("band_alpha", 0) > 0:
            over = Image.new("RGB", (band[2] - band[0], band[3] - band[1]), hcol)
            region = self.im.crop(tuple(band))
            self.im.paste(Image.blend(region, over, e["band_alpha"]), (band[0], band[1]))
        for r, segs in enumerate(e["rows"]):
            ry = y0 + r * pitch
            for sx0, sx1 in segs:
                d.rectangle([x0 + sx0, ry, x0 + sx1 - 1, ry + h - 1], fill=col)
                a, b = max(sx0, hx0), min(sx1, hx1)
                if a < b:  # read covers the differing position -> different base
                    d.rectangle([x0 + a, ry, x0 + b - 1, ry + h - 1], fill=hcol)
        d.rectangle([x0 + cx0, cons_y, x0 + cx1 - 1, cons_y + ch - 1], fill=col)
        if e.get("band_outline_width", 0) > 0:
            w = e["band_outline_width"]
            oc = self.col(e.get("band_outline_color", hcol))
            bx0, by0, bx1, by1 = band
            for rect in ([bx0, by0, bx1 - 1, by0 + w - 1], [bx0, by1 - w, bx1 - 1, by1 - 1],
                         [bx0, by0, bx0 + w - 1, by1 - 1], [bx1 - w, by0, bx1 - 1, by1 - 1]):
                d.rectangle(rect, fill=oc)
        boxes = [band, [x0 + cx0, cons_y, x0 + cx1, cons_y + ch]]
        for lab in e.get("labels", []):
            l = dict(lab)
            l["baseline"] = cons_y + ch + l.pop("dy_below_consensus") if "dy_below_consensus" in l else l["baseline"]
            boxes.append(self.op_text(l))
        return self._bbox_union(boxes)

    # ------------------------------------------------------------------- run
    def run(self):
        for e in self.cfg["edits"]:
            fn = getattr(self, "op_" + e["op"])
            bb = fn(e)
            self.log.append((e.get("name", e["op"]), e["op"], bb))
        out = self.cfg["output"]
        os.makedirs(os.path.dirname(out), exist_ok=True)
        kw = {"dpi": tuple(self.dpi)} if self.dpi else {}
        self.im.save(out, **kw)
        pw = self.cfg.get("preview_width")
        if pw and self.cfg.get("preview"):
            ph = int(round(self.im.height * pw / self.im.width))
            self.im.resize((pw, ph), Image.LANCZOS).save(self.cfg["preview"])
        return self.log


def main():
    cfg_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "fig1_config.json")
    with open(cfg_path) as fh:
        cfg = json.load(fh)
    for k in ("output", "preview"):
        if k in cfg and not os.path.isabs(cfg[k]):
            cfg[k] = os.path.join(os.path.dirname(os.path.abspath(cfg_path)), cfg[k])
    if os.path.abspath(cfg["output"]) == os.path.abspath(cfg["input"]):
        sys.exit("refusing to overwrite the original figure")
    log = Fig(cfg).run()
    if cfg.get("print_boxes", True):
        for name, op, bb in log:
            print("%-28s %-10s %s" % (name, op, bb))
    print("wrote", cfg["output"])


if __name__ == "__main__":
    main()
