"""Reconstruct every stored dual, including projections that yielded no exclusion."""
from base52 import *
from check52 import initial,verify_shape,harmonic,moment_matrix,verify_brackets
from concurrent.futures import ProcessPoolExecutor
import zlib,time
def worker(args):
    phase,j=args;f=P/phase/f'{j:02}.gz'
    if not (P/'stage51.zip').is_file():
        while not f.exists() or f.stat().st_size==0:time.sleep(2)
        while True:
            z=zlib.decompressobj(31);z.decompress(f.read_bytes())
            if z.eof:break
            time.sleep(3)
    count=ratio=shape=0
    for row in map(json.loads,lines(f)):
        w=row[0];A,E=initial(w);count+=1
        if phase=='bracket':verify_brackets(w,A,E,row[1],False);ratio+=len(row[1]);continue
        if phase=='harm':A=harmonic(w,A,E,row[1]);ratio+=len(row[1])
        if phase=='mom':A=moment_matrix(w,A,E,row[1]);ratio+=len(row[1])
        p=row[1 if phase=='regional' else 2];verify_shape(w,A,E,p);shape+=len(p)
    return phase,(count,ratio,shape)
def run(workers=4):
    tasks=[(s,i) for s,n in [('regional',24),('bracket',16),('mom',4),('harm',32)] for i in range(n)]
    totals={}
    with ProcessPoolExecutor(workers)as pool:
        for phase,row in pool.map(worker,tasks):
            prev=totals.get(phase,(0,0,0));totals[phase]=[a+b for a,b in zip(row,prev)]
    return totals
if __name__=='__main__':print(json.dumps(run()),flush=True)
