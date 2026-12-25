"""One Slurm task per field. Run on unlabelled full movies before scoring."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HOLD = 'A1_25 A2_31 A3_35 B1_25 B2_44 B3_25'.split()
DEV = 'A1_10 A1_18 A2_18 A2_25 A3_18 A3_25 B1_14 B1_18 B2_18 B2_25 B3_12 B3_18'.split()
# Cost per changed seed, terminal distance cap in pixels, optional fee per extra daughter
CONFIG = dict(replay=(0, 1000000), stop=(0, 24), anchor=(2, 1000000), both=(2, 24),
              branch=(0, 32, 2), fixed=(0, 32, 2), prior=(2, 32, 2), open=(0, 1000000, 2))


def run(data, root, field, trials):
    assert field in HOLD+DEV
    prep = data/'graph/prep'
    binary = prep/(field+'.bin')
    digest = json.loads((prep/(field+'.json')).read_bytes())['sha256']['.bin']
    assert hashlib.sha256(binary.read_bytes()).hexdigest() == digest
    for trial in trials:
        method, option = trial.split('_')
        assert method in ('kl', 'lns')
        out = root/trial
        out.mkdir(exist_ok=True)
        final = out/(field+'.bin')
        assert not final.exists()
        tmp = final.with_suffix('.partial')
        args = [root/'src/search', binary, method, tmp, '0' if option == 'fixed' else '3']
        if method == 'lns':
            args.append('10')
        elif len(CONFIG[option]) == 3:
            args.append('2')
        print(field, trial, flush=True)
        subprocess.run([*args, *map(str, CONFIG[option])], check=True)
        tmp.replace(final)
        if option == 'replay':
            base = data/'graph'/('kl' if method == 'kl' else 'merge/seed/lns')
            assert final.read_bytes() == (base/final.name).read_bytes(), (method, field)
            print('byte identical', True, flush=True)


if __name__ == '__main__':
    data, root, split, index, *trials = sys.argv[1:]
    fields = {'dev': DEV, 'hold': HOLD}[split]
    run(Path(data), Path(root), fields[int(index)], trials)
