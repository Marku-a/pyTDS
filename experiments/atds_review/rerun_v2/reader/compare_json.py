"""Structural diff + value diff of old vs new reader.json. usage: compare_json.py old new [--md out]"""
import json, sys
def flat(o, p=""):
    if isinstance(o, dict):
        for k, v in o.items(): yield from flat(v, f"{p}.{k}" if p else k)
    elif isinstance(o, list):
        for i, v in enumerate(o): yield from flat(v, f"{p}[{i}]")
    else:
        yield p, o
def shape(o):
    if isinstance(o, dict): return {k: shape(v) for k, v in o.items()}
    if isinstance(o, list): return [shape(v) for v in o]
    return type(o).__name__ if o is not None else "null"
if __name__ == "__main__":
    a, b = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
    ka, kb = [k for k, _ in flat(a)], [k for k, _ in flat(b)]
    print("same key paths and order:", ka == kb, len(ka), len(kb))
    def keys(o):  # dict key structure incl. order, list lengths
        if isinstance(o, dict): return [(k, keys(v)) for k, v in o.items()]
        if isinstance(o, list): return [len(o)] + [keys(v) for v in o]
        return None
    print("same dict-key order + list lengths:", keys(a) == keys(b))
    da, db = dict(flat(a)), dict(flat(b))
    ch = [(k, da[k], db[k]) for k in da if k in db and da[k] != db[k]]
    print("values changed:", len(ch), "of", len(da))
