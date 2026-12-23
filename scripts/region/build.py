"""Build against the upstream zerop/cpp directory at df3f4d7f761d06ee7f72639d5add8f77b775f7ea."""
import argparse
from pathlib import Path
import subprocess,tempfile,hashlib
p=argparse.ArgumentParser()
p.add_argument('--cpp',type=Path,required=True)
p.add_argument('--cxx',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
args=p.parse_args()
src=Path(__file__).resolve().with_name('region.cpp')
code=(args.cpp/'sw_gotoh_t548_aln.cpp').read_text()
with tempfile.TemporaryDirectory() as temp:
    (Path(temp)/'alignment.inc').write_text(code[:code.index('int main(')].replace('#include <omp.h>',''))
    subprocess.run([str(args.cxx.absolute()),'-O3','-std=c++17','-ffp-contract=off','-msimd128','-fno-exceptions',
        '-mexec-model=reactor','-I'+str(args.cpp.resolve()),'-I'+temp,str(src),
        '-Wl,--export=malloc,--export=free,--export=align_region,--strip-all,--max-memory=134217728',
        '-o',str(args.out.resolve())],check=True)
print(args.out,args.out.stat().st_size,hashlib.sha256(args.out.read_bytes()).hexdigest())
