#!/usr/bin/env python3
"""Text layer of a dvips PostScript file that uses bitmap fonts (no ToUnicode).

usage: python3 -I dvips_text.py FILE.ps [firstPage lastPage]

Reads the strings shown by the dvips page operators, maps them through the TeX
font encodings (T1 for ec*, OT1 for cmr/cmbx/cmti, OML for cmmi, OMS for cmsy,
OMX for cmex, AMS msbm) and prints one line per baseline.  Superscripts and
subscripts are marked ^{...} and _{...}.  Read-only; the input is treated as data.
"""
import re
import sys

GREEK_CAPS = "ΓΔΘΛΞΠΣΥΦΨΩ"


def t1_table():
    t = {}
    low = ["`", "´", "^", "~", "¨", "˝", "°", "ˇ", "˘", "¯", "˙", "¸", "˛", ",", "‹", "›",
           "“", "”", "„", "«", "»", "–", "—", "", "‰", "ı", "ȷ", "ff", "fi", "fl", "ffi", "ffl"]
    for i, s in enumerate(low):
        t[i] = s
    for i in range(0x20, 0x7F):
        t[i] = chr(i)
    t[0x20] = " "
    t[0x27] = "'"
    t[0x60] = "`"
    t[0x7F] = "-"
    for i in range(0xC0, 0x100):
        t[i] = bytes([i]).decode("latin-1")
    t[0xD7] = "Œ"
    t[0xF7] = "œ"
    t[0xDF] = "SS"
    t[0xFF] = "ß"
    return t


def ot1_table():
    t = {}
    for i, ch in enumerate(GREEK_CAPS):
        t[i] = ch
    low = {0x0B: "ff", 0x0C: "fi", 0x0D: "fl", 0x0E: "ffi", 0x0F: "ffl", 0x10: "ı", 0x11: "ȷ",
           0x12: "`", 0x13: "´", 0x14: "ˇ", 0x15: "˘", 0x16: "¯", 0x17: "°", 0x18: "¸",
           0x19: "ß", 0x1A: "æ", 0x1B: "œ", 0x1C: "ø", 0x1D: "Æ", 0x1E: "Œ", 0x1F: "Ø"}
    t.update(low)
    for i in range(0x21, 0x7F):
        t[i] = chr(i)
    t[0x22] = "”"
    t[0x3C] = "¡"
    t[0x3E] = "¿"
    t[0x5C] = "“"
    t[0x5E] = "^"
    t[0x5F] = "˙"
    t[0x7B] = "–"
    t[0x7C] = "—"
    t[0x7D] = "˝"
    t[0x7E] = "~"
    t[0x7F] = "¨"
    return t


def oml_table():
    t = {}
    for i, ch in enumerate(GREEK_CAPS):
        t[i] = ch
    greek = "αβγδϵζηθικλμνξπρστυφχψωεϑϖϱςϕ"
    for i, ch in enumerate(greek):
        t[0x0B + i] = ch
    for i in range(0x30, 0x3A):
        t[i] = chr(i)
    t.update({0x3A: ".", 0x3B: ",", 0x3C: "<", 0x3D: "/", 0x3E: ">", 0x3F: "⋆", 0x40: "∂",
              0x60: "ℓ", 0x7B: "ı", 0x7C: "ȷ", 0x7D: "℘", 0x7E: "⃗", 0x2E: "▷", 0x2F: "◁"})
    for i in range(0x41, 0x5B):
        t[i] = chr(i)
    for i in range(0x61, 0x7B):
        t[i] = chr(i)
    return t


def oms_table():
    s = ("−·×∗÷⋄±∓⊕⊖⊗⊘⊙◯∘•≍≡⊆⊇≤≥⪯⪰∼≈⊂⊃≪≫≺≻←→↑↓↔↗↘≃⇐⇒⇑⇓⇔↖↙∝′∞∈∋△▽̸↦∀∃¬∅ℜℑ⊤⊥ℵ")
    t = {}
    for i, ch in enumerate(s):
        t[i] = ch
    for i in range(0x41, 0x5B):
        t[i] = chr(i)  # calligraphic capitals
    rest = "∪∩⊎∧∨⊢⊣⌊⌋⌈⌉{}⟨⟩|‖↕⇕\\≀√⨿∇∫⊔⊓⊑⊒§†‡¶♣♢♡♠"
    for i, ch in enumerate(rest):
        t[0x5B + i] = ch
    return t


def omx_table():
    t = {}
    seq = ["(", ")", "[", "]", "⌊", "⌋", "⌈", "⌉", "{", "}", "⟨", "⟩", "|", "‖", "/", "\\",
           "(", ")", "(", ")", "[", "]", "⌊", "⌋", "⌈", "⌉", "{", "}", "⟨", "⟩", "/", "\\",
           "(", ")", "[", "]", "⌊", "⌋", "⌈", "⌉", "{", "}", "⟨", "⟩", "/", "\\", "/", "\\"]
    for i, s in enumerate(seq):
        t[i] = s
    t.update({0x50: "∑", 0x51: "∏", 0x52: "∫", 0x53: "⋃", 0x54: "⋂", 0x56: "⋀", 0x57: "⋁",
              0x58: "∑", 0x59: "∏", 0x5A: "∫", 0x5B: "⋃", 0x5C: "⋂", 0x5E: "⋀", 0x5F: "⋁",
              0x70: "√", 0x71: "√", 0x72: "√", 0x73: "√", 0x74: "√",
              0x30: "(", 0x31: ")", 0x32: "[", 0x33: "]", 0x34: "[", 0x35: "]", 0x36: "[", 0x37: "]",
              0x38: "{", 0x39: "}", 0x3A: "{", 0x3B: "}", 0x3C: "{", 0x3D: "}", 0x3E: "|", 0x3F: "|",
              0x40: "(", 0x41: ")", 0x42: "(", 0x43: ")", 0x68: "[", 0x69: "]", 0x6E: "{", 0x6F: "}"})
    return t


def msbm_table():
    t = {}
    bb = {"Z": "ℤ", "N": "ℕ", "Q": "ℚ", "R": "ℝ", "C": "ℂ", "F": "𝔽", "P": "ℙ", "H": "ℍ"}
    for i in range(0x41, 0x5B):
        t[i] = bb.get(chr(i), "bb" + chr(i))
    t[0x2D] = "∤"
    t[0x3F] = "∅"
    t[0x72] = "∖"
    return t


TABLES = {"t1": t1_table(), "ot1": ot1_table(), "oml": oml_table(), "oms": oms_table(),
          "omx": omx_table(), "msbm": msbm_table()}


def encoding_of(texname):
    n = texname.lower()
    if n.startswith("ec") or n.startswith("tc"):
        return "t1"
    if n.startswith("cmmi") or n.startswith("cmmib"):
        return "oml"
    if n.startswith("cmsy") or n.startswith("cmbsy"):
        return "oms"
    if n.startswith("cmex"):
        return "omx"
    if n.startswith("msbm"):
        return "msbm"
    return "ot1"


def decode(raw, enc, fontname):
    tab = TABLES[enc]
    out = []
    for b in raw:
        if b in tab:
            out.append(tab[b])
        else:
            out.append("⟦%s:%02X⟧" % (fontname, b))
    return "".join(out)


TOKEN = re.compile(rb"\s*(?:(\()|(<[0-9A-Fa-f\s]*>)|([^\s()<>]+))")


def tokens(data):
    i = 0
    n = len(data)
    while i < n:
        m = TOKEN.match(data, i)
        if not m:
            i += 1
            continue
        if m.group(1):
            j = m.end()
            depth = 1
            buf = bytearray()
            while j < n and depth:
                c = data[j]
                if c == 0x5C:  # backslash
                    j += 1
                    c2 = data[j]
                    if 0x30 <= c2 <= 0x37:
                        k = j
                        v = 0
                        cnt = 0
                        while k < n and cnt < 3 and 0x30 <= data[k] <= 0x37:
                            v = v * 8 + data[k] - 0x30
                            k += 1
                            cnt += 1
                        buf.append(v & 255)
                        j = k
                        continue
                    if c2 == 0x0A:
                        j += 1
                        continue
                    mp = {0x6E: 10, 0x72: 13, 0x74: 9, 0x62: 8, 0x66: 12}
                    buf.append(mp.get(c2, c2))
                    j += 1
                    continue
                if c == 0x28:
                    depth += 1
                elif c == 0x29:
                    depth -= 1
                    if depth == 0:
                        j += 1
                        break
                if c != 0x0A:
                    buf.append(c)
                j += 1
            yield ("s", bytes(buf))
            i = j
        elif m.group(2):
            i = m.end()
        else:
            yield ("n", m.group(3).decode("latin-1"))
            i = m.end()


class Page:
    def __init__(self):
        self.lines = []      # list of (y, [chunks])
        self.x = 0.0
        self.y = 0.0
        self.base = None
        self.cur = []
        self.script = 0
        self.pending_space = False

    def close_script(self):
        if self.script:
            self.cur.append("}")
            self.script = 0

    def newline(self, y):
        self.close_script()
        if self.cur:
            self.lines.append((self.base, "".join(self.cur)))
        self.cur = []
        self.base = y
        self.pending_space = False

    def moveto(self, x, y):
        if self.base is None:
            self.base = y
        dy = y - self.base
        if abs(dy) > 62:
            self.newline(y)
        else:
            want = 0 if abs(dy) < 6 else (1 if dy < 0 else -1)
            if want != self.script:
                self.close_script()
                if want == 1:
                    self.cur.append("^{")
                elif want == -1:
                    self.cur.append("_{")
                self.script = want
            if x - self.x > 13 or x < self.x - 200:
                self.pending_space = True
        self.x, self.y = x, y

    def rmove(self, dx):
        if dx > 13:
            self.pending_space = True
        self.x += dx

    def show(self, text):
        if self.pending_space and self.cur and not self.cur[-1].endswith((" ", "{")):
            self.cur.append(" ")
        self.pending_space = False
        self.cur.append(text)
        self.x += 8 * len(text)   # widths unknown; rough advance only for the space test

    def finish(self):
        self.newline(None)
        return [s for (_, s) in self.lines]


def extract(path, first, last):
    data = open(path, "rb").read()
    fonts = {}
    for m in re.finditer(rb"%DVIPSBitmapFont: (F[A-Za-z]+) (\S+)", data):
        fonts[m.group(1).decode()] = m.group(2).decode()
    starts = [m.start() for m in re.finditer(rb"%%Page: ", data)]
    end = data.find(b"%%Trailer")
    if end < 0:
        end = len(data)
    starts.append(end)
    out = ["[pages in file: %d; fonts: %s]" % (len(starts) - 1,
                                                ", ".join("%s=%s" % kv for kv in sorted(fonts.items())))]
    for pno in range(first, min(last, len(starts) - 1) + 1):
        body = data[starts[pno - 1]:starts[pno]]
        nl = body.find(b"\n")
        body = body[nl + 1:]
        pg = Page()
        stack = []
        font = None
        delta = 0.0
        for kind, val in tokens(body):
            if kind == "s":
                stack.append(val)
                continue
            if val in fonts:
                font = val
                continue
            try:
                stack.append(float(val))
                continue
            except ValueError:
                pass
            op = val

            def pop_num():
                while stack:
                    v = stack.pop()
                    if isinstance(v, float):
                        return v
                return 0.0

            def pop_str():
                while stack:
                    v = stack.pop()
                    if isinstance(v, bytes):
                        return v
                return b""

            def show(raw):
                if font is None:
                    return
                name = fonts[font]
                pg.show(decode(raw, encoding_of(name), name))

            if op == "a":
                y = pop_num()
                x = pop_num()
                pg.moveto(x, y)
            elif op == "y":
                y = pop_num()
                x = pop_num()
                show(pop_str())
                pg.moveto(x, y)
            elif op == "b":
                dx = pop_num()
                show(pop_str())
                delta = dx
                pg.rmove(dx)
            elif op in "cdefghijk" and len(op) == 1:
                show(pop_str())
                delta = delta + ("cdefghijk".index(op) - 4)
                pg.rmove(delta)
            elif op in "lmnoqrst" and len(op) == 1:
                show(pop_str())
                pg.rmove({"l": -4, "m": -3, "n": -2, "o": -1, "q": 1, "r": 2, "s": 3, "t": 4}[op])
            elif op == "p":
                show(pop_str())
            elif op == "w":
                pg.rmove(pop_num())
            elif op == "x":
                dy = pop_num()
                pg.moveto(pg.x, pg.y + dy)
            elif op in ("bop", "eop", "end", "TeXDict", "begin"):
                stack.clear()
            else:
                # rules (v, V), specials and anything else: ignore, keep going
                if op in ("v", "V"):
                    stack.clear()
        out.append("\n===== page %d =====" % pno)
        out.extend(pg.finish())
    return "\n".join(out)


if __name__ == "__main__":
    path = sys.argv[1]
    a = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    b = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 6
    sys.stdout.write(extract(path, a, b) + "\n")
