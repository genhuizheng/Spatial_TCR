#!/usr/bin/env python3
"""Minimal read-only parser for R .rds files (XDR serialization v2/v3) holding base R objects: vectors, lists,
data.frames, factors, attributes, ALTREP compact sequences / wrappers / deferred strings. No R needed.

Used for the GSE238071 OSF files, which are plain lists / data.frames (no Seurat / SPATA S4 slots are needed).
S4 objects are returned as attribute dicts; closures, environments and byte code are returned as opaque markers.

    from rds_read import read_rds, to_py
    obj = to_py(read_rds("x.rds"))        # data.frame -> pandas.DataFrame, named list -> dict, factor -> Categorical

    python scripts/rds_read.py x.rds      # prints the structure
"""
import gzip
import struct
import sys

import numpy as np
import pandas as pd

NA_INT = -2147483648


class RObj:
    __slots__ = ("t", "v", "attr")

    def __init__(self, t, v=None, attr=None):
        self.t, self.v, self.attr = t, v, attr or {}

    def __repr__(self):
        return f"RObj(type={self.t}, len={len(self.v) if hasattr(self.v, '__len__') else '-'}, attr={list(self.attr)})"


class Parser:
    def __init__(self, data):
        self.b, self.i, self.refs = data, 0, []

    def int(self):
        v = struct.unpack_from(">i", self.b, self.i)[0]; self.i += 4; return v

    def length(self):
        n = self.int()
        if n == -1:
            hi, lo = self.int(), self.int(); n = (hi << 32) + lo
        return n

    def arr(self, dt, n, size):
        a = np.frombuffer(self.b, dtype=dt, count=n, offset=self.i).astype(dt[1:]); self.i += n * size; return a

    def charsxp(self, flags):
        n = self.int()
        if n == -1:
            return None
        s = self.b[self.i:self.i + n]; self.i += n
        return s.decode("utf-8", "replace")

    def attrs(self, has):
        if not has:
            return {}
        return pairlist_to_dict(self.item())

    def strvec(self):
        self.int(); n = self.int()
        return [self.item() for _ in range(n)]

    def item(self):
        flags = self.int()
        t = flags & 0xFF
        has_attr, has_tag = bool(flags & (1 << 9)), bool(flags & (1 << 10))
        if t == 254:
            return None
        if t in (242, 241, 253, 252, 251, 250):
            return RObj("env_marker", t)
        if t == 255:
            idx = flags >> 8
            if idx == 0:
                idx = self.int()
            return self.refs[idx - 1]
        if t == 247:  # PERSISTSXP
            o = RObj("persist", self.strvec()); self.refs.append(o); return o
        if t == 1:  # SYMSXP
            o = RObj("sym", None); self.refs.append(o); c = self.item(); o.v = c; return o
        if t in (248, 249):  # PACKAGESXP / NAMESPACESXP
            o = RObj("namespace", self.strvec()); self.refs.append(o); return o
        if t == 4:  # ENVSXP
            o = RObj("env", None); self.refs.append(o); self.int()
            enclos, frame, hashtab, attr = self.item(), self.item(), self.item(), self.item()
            o.v = dict(frame=frame, hashtab=hashtab); return o
        if t in (2, 3, 5, 6, 17, 239, 240):  # pairlists, closures, promises, language
            head = RObj("pairlist", []); cur, first = head, True
            while True:
                if not first:
                    flags = self.int(); t = flags & 0xFF
                    has_attr, has_tag = bool(flags & (1 << 9)), bool(flags & (1 << 10))
                    if t == 254:
                        break
                    if t not in (2, 3, 5, 6, 17, 239, 240):
                        self.i -= 4; tail = self.item(); cur.v.append((None, tail)); break
                first = False
                attr = self.attrs(has_attr) if t not in (239, 240) else self.attrs(True)
                tag = self.item() if has_tag else None
                car = self.item()
                if not head.attr and attr:
                    head.attr = attr
                head.v.append((tag.v if isinstance(tag, RObj) and tag.t == "sym" else None, car))
                if len(head.v) == 1 and t in (3, 5, 6, 240):
                    head.t = {3: "closure", 5: "promise", 6: "lang", 240: "lang"}[t]
            return head
        if t == 9:
            return self.charsxp(flags)
        if t in (10, 13):
            n = self.length(); v = self.arr(">i4", n, 4)
            return RObj("lgl" if t == 10 else "int", v, self.attrs(has_attr))
        if t == 14:
            n = self.length(); return RObj("real", self.arr(">f8", n, 8), self.attrs(has_attr))
        if t == 15:
            n = self.length(); return RObj("cplx", self.arr(">c16", n, 16), self.attrs(has_attr))
        if t == 16:
            n = self.length(); v = [None] * n
            for k in range(n):
                f2 = self.int()
                v[k] = self.charsxp(f2)
            return RObj("str", v, self.attrs(has_attr))
        if t in (19, 20):
            n = self.length(); v = [self.item() for _ in range(n)]
            return RObj("list", v, self.attrs(has_attr))
        if t == 24:
            n = self.length(); v = self.b[self.i:self.i + n]; self.i += n
            return RObj("raw", v, self.attrs(has_attr))
        if t == 25:
            return RObj("S4", None, self.attrs(has_attr))
        if t in (22, 23):  # EXTPTR / WEAKREF
            o = RObj("extptr"); self.refs.append(o)
            if t == 22:
                self.item(); self.item()
            o.attr = self.attrs(has_attr); return o
        if t == 238:  # ALTREP
            info, state, attr = self.item(), self.item(), self.item()
            cls = info.v[0][1].v if isinstance(info, RObj) and info.v else None
            o = altrep(cls, state); o.attr = pairlist_to_dict(attr); return o
        if t == 21:
            raise NotImplementedError("byte code (BCODESXP) is not supported")
        raise NotImplementedError(f"SEXP type {t} at byte {self.i}")


def altrep(cls, state):
    if cls == "compact_intseq":
        n, start, inc = state.v[:3]
        return RObj("int", (start + inc * np.arange(int(n))).astype(np.int64))
    if cls == "compact_realseq":
        n, start, inc = state.v[:3]
        return RObj("real", start + inc * np.arange(int(n)))
    if cls == "deferred_string":
        src = state.v[0][1] if state.t == "pairlist" else state
        return RObj("str", [str(x) for x in np.asarray(src.v)])
    if cls and cls.startswith("wrap_"):
        return state.v[0] if state.t == "list" else state
    raise NotImplementedError(f"ALTREP class {cls}")


def pairlist_to_dict(pl):
    if pl is None:
        return {}
    return {k: v for k, v in pl.v} if isinstance(pl, RObj) and pl.t == "pairlist" else {}


def read_rds(path):
    with open(path, "rb") as fh:
        head = fh.read(2)
    data = gzip.open(path).read() if head == b"\x1f\x8b" else open(path, "rb").read()
    if data[:2] != b"X\n":
        raise ValueError("only XDR (binary 'X') serialization is supported")
    p = Parser(data); p.i = 2
    ver = p.int(); p.int(); p.int()
    if ver == 3:
        n = p.int(); p.i += n
    return p.item()


def to_py(o):
    if not isinstance(o, RObj):
        return o
    cls = o.attr.get("class")
    cls = cls.v if isinstance(cls, RObj) else []
    if o.t in ("int", "lgl", "real", "str", "cplx"):
        v = o.v
        if o.t == "int" and "levels" in o.attr:
            lev = o.attr["levels"].v
            codes = np.asarray(v, dtype=np.int64) - 1
            codes[np.asarray(v) == NA_INT] = -1
            return pd.Categorical.from_codes(codes, categories=pd.Index(lev).astype(str))
        if o.t == "int":
            v = np.where(np.asarray(v) == NA_INT, np.nan, v) if (np.asarray(v) == NA_INT).any() else np.asarray(v)
        if o.t == "lgl":
            a = np.asarray(v); v = np.where(a == NA_INT, np.nan, a.astype(float)) if (a == NA_INT).any() else a.astype(bool)
        names = o.attr.get("names")
        if names is not None and len(names.v) == len(v):
            return pd.Series(v, index=names.v)
        return np.asarray(v, dtype=object) if o.t == "str" else v
    if o.t == "list":
        if "data.frame" in cls:
            names = o.attr["names"].v
            cols = {n: to_py(x) for n, x in zip(names, o.v)}
            cols = {k: (v.values if isinstance(v, pd.Series) else v) for k, v in cols.items()}
            rn = o.attr.get("row.names")
            df = pd.DataFrame(cols)
            if isinstance(rn, RObj) and rn.t == "str" and len(rn.v) == len(df):
                df.index = rn.v
            return df
        names = o.attr.get("names")
        items = [to_py(x) for x in o.v]
        return dict(zip(names.v, items)) if names is not None else items
    if o.t == "S4":
        return {"__S4__": cls, **{k: to_py(v) for k, v in o.attr.items() if k != "class"}}
    return o


def describe(x, depth=0, maxd=3, name="."):
    pad = "  " * depth
    if isinstance(x, pd.DataFrame):
        print(f"{pad}{name}: DataFrame {x.shape}; columns {list(x.columns)[:25]}")
    elif isinstance(x, dict):
        print(f"{pad}{name}: dict[{len(x)}] keys {list(x)[:12]}")
        if depth < maxd:
            for k in list(x)[:12]:
                describe(x[k], depth + 1, maxd, str(k))
    elif isinstance(x, list):
        print(f"{pad}{name}: list[{len(x)}]")
        if depth < maxd:
            for k, v in enumerate(x[:5]):
                describe(v, depth + 1, maxd, f"[{k}]")
    else:
        print(f"{pad}{name}: {type(x).__name__} {getattr(x, 'shape', '')} {str(x)[:80]!r}")


if __name__ == "__main__":
    for f in sys.argv[1:]:
        describe(to_py(read_rds(f)), name=f)
