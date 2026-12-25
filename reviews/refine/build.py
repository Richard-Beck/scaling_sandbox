"""Build the pinned graph implementation with optional changes in a fresh folder."""
from pathlib import Path
import hashlib
import subprocess
import sys
import zipfile

ARCHIVE = 'e4822612517372a3e7f15b3798f0bd8e21d8dcad4501c00b6f02188cc9e14843'


def change(text, before, after):
    assert text.count(before) == 1
    return text.replace(before, after)


def build(data, out):
    archive = data/'graph/merge/merge_sources.zip'
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == ARCHIVE
    out.mkdir()
    with zipfile.ZipFile(archive) as z:
        for name in ('search.cpp', 'cover.hpp', 'cycle/clock.cpp', 'cycle/refine.py',
                     'segment/fit_segment.py', 'emit.py', 'fit.py'):
            dst = out/name
            dst.parent.mkdir(exist_ok=True)
            dst.write_bytes(z.read('tools/incucyte159/graph/'+name))
    # Boundary distance in native pixels. Apply the same cap in the block solver,
    # global cover, spatial checks and emitted terminal edge weights.
    h = out/'cover.hpp'
    code = change(h.read_text(), 'namespace cover {',
                  'namespace cover {\ninline double maxExit = 1e6;')
    code = change(code, 'std::min({x + .5', 'std::min({maxExit, x + .5')
    code = change(code, 'namespace cover {', 'namespace cover {\ninline double forkFee = 0.;')
    # A free exit may still be worth replacing if that avoids a fork charge.
    code = change(code, "if (ca[i]<=0.) continue;", "if (ca[i]<=0. && forkFee==0.) continue;")
    h.write_text(change(code, 'fallback(b,cb,ib);', 'fallback(b,cb,ib,forkFee);'))
    p = out/'search.cpp'
    code = change(p.read_text(), 'struct Node{', 'double edit;\nstruct Node{\n    double unary=0;')
    code = change(code, 'a.owner=on?i:0;', '''a.owner=on?i:0;
            a.unary=on?-edit:edit;''')
    code = change(code, 'value+=v[i].fg;', '''value+=v[i].fg;
            if(live(i))value+=v[i].unary;''')
    code = change(code, 'assert(target!=old);', '''assert(target!=old);
        image+=(old==i?-1:1)*v[i].unary;''')
    code = change(code, 'assert(argc>=5);', '''assert(argc==7||argc==8);
    edit=stod(argv[argc-2]); cover::maxExit=stod(argv[argc-1]);
    assert(edit>=0 && cover::maxExit>0); argc-=2;''')
    # The mirror image of the existing extra-parent charge. A matching edge
    # pays neither fee. Only unmatched real leaves or extra fixed arms pay.
    code = change(code, 'if(!d && links.size()>1)',
                  'if(d && links.size()>1)temporal+=cover::forkFee*(links.size()-1);\n'
                  '                if(!d && links.size()>1)')
    code = change(code, 'if(extraParent>0.){', """if(cover::forkFee>0.){
            int excess=0;
            for(auto [i,j]:old)if(i)excess++;
            for(int i:s[0].all)if(f[t].live(i))excess--;
            assert(excess>=0);
            before+=cover::forkFee*excess;
        }
        if(extraParent>0.){""")
    code = change(code, 'd?0.:extraParent', 'd?cover::forkFee:extraParent')
    code = change(code, 'assert(argc==7||argc==8);', """if(argc==9){
        cover::forkFee=stod(argv[8]); assert(cover::forkFee>=0); argc--;
    }
    assert(argc==7||argc==8);""")
    p.write_text(code)
    cmd = ['g++', '-O3', '-std=c++17', '-Wall']
    subprocess.run(cmd+['search.cpp', '-o', 'search'], cwd=out, check=True)
    subprocess.run(cmd+['-shared', '-fPIC', 'cycle/clock.cpp', '-o', 'clock.so'], cwd=out, check=True)


if __name__ == '__main__':
    build(*map(Path, sys.argv[1:]))
