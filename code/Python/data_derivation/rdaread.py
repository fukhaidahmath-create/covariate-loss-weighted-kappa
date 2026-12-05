"""Minimal reader for R .rda/.RData files (XDR serialization v2/v3).

Supports the object types found in data packages: data frames of numeric,
integer, logical, character and factor columns, plus pairlists, symbols and
common ALTREP compact sequences. Returns plain Python structures; the helper
`to_frame` converts an R data.frame into a pandas DataFrame.
"""
import bz2, gzip, lzma, struct, sys
import numpy as np


class RObj:
    def __init__(self, rtype, value, attr=None):
        self.rtype, self.value, self.attr = rtype, value, attr or {}

    def __repr__(self):
        return f"RObj({self.rtype}, len={len(self.value) if hasattr(self.value, '__len__') else 1}, attr={list(self.attr)})"


class Reader:
    def __init__(self, buf):
        self.b, self.p, self.refs = buf, 0, []

    def int(self):
        v = struct.unpack(">i", self.b[self.p:self.p + 4])[0]
        self.p += 4
        return v

    def length(self):
        n = self.int()
        if n == -1:
            hi, lo = self.int(), self.int()
            n = (hi << 32) + lo
        return n

    def bytes(self, n):
        v = self.b[self.p:self.p + n]
        self.p += n
        return v

    def pairlist_to_dict(self, pl):
        out = {}
        while pl is not None and pl.rtype == "LIST":
            tag, car, cdr = pl.value
            out[tag] = car
            pl = cdr
        return out

    def item(self):
        flags = self.int()
        t = flags & 0xFF
        has_attr, has_tag = bool(flags & (1 << 9)), bool(flags & (1 << 10))
        if t == 254:
            return None
        if t in (253, 242, 241, 252, 251, 250):
            return RObj("SPECIAL", t)
        if t == 255:  # REFSXP
            idx = flags >> 8
            if idx == 0:
                idx = self.int()
            return self.refs[idx - 1]
        if t == 1:  # SYMSXP
            name = self.item()
            obj = RObj("SYM", name)
            self.refs.append(obj)
            return obj
        if t in (247, 248, 249):  # persist / package / namespace
            if t != 247:
                # STRSXP-like info: int 0 then length + charsxps
                self.int()
                n = self.length()
                info = [self.item() for _ in range(n)]
            else:
                self.int(); n = self.length(); info = [self.item() for _ in range(n)]
            obj = RObj("NS", info)
            self.refs.append(obj)
            return obj
        if t == 4:  # ENVSXP
            obj = RObj("ENV", None)
            self.refs.append(obj)
            locked = self.int()
            enclos, frame, hashtab, attr = self.item(), self.item(), self.item(), self.item()
            return obj
        if t in (2, 6, 17, 239, 240):  # LISTSXP, LANGSXP, DOTSXP, ATTRLIST, ATTRLANG
            attr = self.item() if (has_attr or t in (239, 240)) else None
            tag = self.item() if has_tag else None
            car = self.item()
            cdr = self.item()
            tname = tag.value if isinstance(tag, RObj) and tag.rtype == "SYM" else None
            return RObj("LIST" if t in (2, 239) else "LANG", (tname, car, cdr),
                        self.pairlist_to_dict(attr) if attr else None)
        if t == 9:  # CHARSXP
            n = self.int()
            if n == -1:
                return None
            return self.bytes(n).decode("utf-8", errors="replace")
        if t in (10, 13):  # LGLSXP, INTSXP
            n = self.length()
            v = np.frombuffer(self.bytes(4 * n), dtype=">i4").astype(np.int64)
            v = v.astype(float); v[v == -2147483648] = np.nan
            obj = RObj("LGL" if t == 10 else "INT", v)
        elif t == 14:  # REALSXP
            n = self.length()
            obj = RObj("REAL", np.frombuffer(self.bytes(8 * n), dtype=">f8").astype(float))
        elif t == 16:  # STRSXP
            n = self.length()
            obj = RObj("STR", [self.item() for _ in range(n)])
        elif t in (19, 20):  # VECSXP, EXPRSXP
            n = self.length()
            obj = RObj("VEC", [self.item() for _ in range(n)])
        elif t == 238:  # ALTREP
            info, state, attr = self.item(), self.item(), self.item()
            cls = info.value[1].value if info is not None else ""
            if cls == "compact_intseq":
                n, start, inc = state.value[:3]
                v = start + inc * np.arange(int(n))
                obj = RObj("INT", v.astype(float))
            elif cls == "compact_realseq":
                n, start, inc = state.value[:3]
                obj = RObj("REAL", start + inc * np.arange(int(n)))
            elif cls.startswith("wrap_"):
                obj = state.value[0]
            elif cls == "deferred_string":
                base = state.value[0] if isinstance(state.value, tuple) else state
                obj = RObj("STR", [str(x) for x in base.value])
            else:
                raise ValueError(f"unsupported ALTREP class {cls}")
            if attr is not None:
                obj.attr = self.pairlist_to_dict(attr)
            return obj
        else:
            raise ValueError(f"unsupported SEXP type {t} at byte {self.p}")
        if has_attr:
            obj.attr = self.pairlist_to_dict(self.item())
        return obj


def read_rda(path):
    raw = open(path, "rb").read()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    elif raw[:3] == b"BZh":
        raw = bz2.decompress(raw)
    elif raw[:6] == b"\xfd7zXZ\x00":
        raw = lzma.decompress(raw)
    if not raw.startswith((b"RDX2\n", b"RDX3\n")):
        raise ValueError("not an XDR rda file")
    r = Reader(raw)
    r.p = 5
    assert r.bytes(2) == b"X\n"
    version = r.int(); r.int(); r.int()
    if version == 3:
        r.bytes(r.int())
    top = r.item()
    return r.pairlist_to_dict(top)


def to_frame(obj):
    import pandas as pd
    names = obj.attr["names"].value
    cols = {}
    for nm, col in zip(names, obj.value):
        v = col.value
        if "levels" in col.attr:
            levels = col.attr["levels"].value
            v = [levels[int(i) - 1] if not np.isnan(i) else None for i in v]
        cols[nm] = v
    return pd.DataFrame(cols)


if __name__ == "__main__":
    d = read_rda(sys.argv[1])
    for k, v in d.items():
        print(k, v)
        try:
            df = to_frame(v)
            print(df.head()); print(df.shape)
        except Exception as e:
            print("not a frame:", e)
