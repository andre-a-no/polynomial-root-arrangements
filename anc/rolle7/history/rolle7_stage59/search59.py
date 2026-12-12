from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

def search(binary,tails,data,shapes,out,trials,cap,seed,n,controls=False):
    out.mkdir(exist_ok=True,parents=True)
    def run(i):
        with data.open() as f,(out/f'{i}.log').open('w') as g:
            subprocess.run([binary,tails,shapes,*map(str,[trials,i,n,cap,seed])]+(['controls'] if controls else []),stdin=f,stdout=g,check=True)
    with ThreadPoolExecutor(n) as pool:list(pool.map(run,range(n)))

if __name__=='__main__':
    import sys
    search(*map(Path,sys.argv[1:6]),*map(int,sys.argv[6:10]),len(sys.argv)>10)
