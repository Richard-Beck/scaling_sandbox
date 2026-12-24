"""Report paired accuracy on sources with all required masks matched by both fits."""
import json
import sys
from pathlib import Path
from score import score


def run(cache, baseline='conservative'):
    refs = json.loads((cache/'reference.json').read_bytes())
    def audit(v):
        mapped = {}
        for k, record in json.loads((cache/(v+'.json')).read_bytes()).items():
            counts = {}
            score(refs[k], record, audit=counts)
            mapped.update({(k,i):ok for i,(complete,ok) in counts.items() if complete})
        return mapped

    a = audit(baseline)
    for name in json.loads((cache/'variants.json').read_bytes()):
        b = audit(name)
        common = a.keys() & b.keys()
        print(name, len(common), sum(a[k] for k in common), sum(b[k] for k in common))
        if name in ('joint', 'p55', 'p70', 'p85'):
            print('Differences', sorted(k for k in a.keys() | b.keys() if a.get(k)!=b.get(k)))


if __name__ == '__main__':
    run(Path(sys.argv[1]))
