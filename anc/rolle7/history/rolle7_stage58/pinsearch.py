from pathlib import Path
import concurrent.futures,subprocess,sys
def search(binary,source,folder,n,seed,cap):
    folder.mkdir(exist_ok=True,parents=True)
    def run(i):
        with source.open()as f,(folder/f'{i}.log').open('w')as g:subprocess.run([binary,str(i),str(n),str(seed),str(cap)],stdin=f,stdout=g,check=True)
    with concurrent.futures.ThreadPoolExecutor(n)as ex:list(ex.map(run,range(n)))
if __name__=='__main__':search(*map(Path,sys.argv[1:4]),*map(int,sys.argv[4:]))
