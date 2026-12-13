"""Reproduce the search plans of the archived stage independently of the verification."""
import argparse,gzip,json,subprocess,tempfile
from pathlib import Path
from dispatch import execute
root=Path(__file__).resolve().parent
def main():
    arg=argparse.ArgumentParser()
    arg.add_argument('pass_name');arg.add_argument('--workers',type=int,default=4);v=arg.parse_args()
    s=json.loads((root/'summary.json').read_text());item=next(x for x in s['passes'] if x['name']==v.pass_name)
    engine={'balance':'balanced.cpp','strata':'stratified.cpp'}.get(item['name'],'cover46.cpp')
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td);bin=tmp/'cover'
        subprocess.run(['g++','-O3','-std=c++17',root/engine,'-o',bin],check=True)
        words=tmp/'target';words.write_bytes(gzip.decompress((root/'runs'/(v.pass_name+'.targets.gz')).read_bytes()))
        execute(words,tmp/'search',bin,item['depth'],item['budget'],v.workers)
        assert (tmp/'search/union.txt').read_bytes()==gzip.decompress((root/'runs'/(v.pass_name+'.excluded.gz')).read_bytes())
if __name__=='__main__':main()
