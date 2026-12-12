from pathlib import Path
import concurrent.futures,subprocess,sys
def search(binary,input_file,modes,outdir,trials,cap,seed,workers):
    outdir.mkdir(parents=True,exist_ok=True)
    def run(i):
        with input_file.open()as f,(outdir/f'{i}.log').open('w')as g:
            subprocess.run([binary,modes,str(trials),str(i),str(workers),str(cap),str(seed)],stdin=f,stdout=g,check=True)
    with concurrent.futures.ThreadPoolExecutor(workers) as e:list(e.map(run,range(workers)))
if __name__=='__main__':search(*map(Path,sys.argv[1:5]),*map(int,sys.argv[5:]))
