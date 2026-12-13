from base57 import *
import algrun56 as runner,subprocess
from concurrent.futures import ProcessPoolExecutor
def main():
    mode_list='6_3013_22 6_3023_21 6_3012_21 5_302_22 5_313_22 5_302_23 6_412_213 6_51_312_22 6_51_323_22 6_51_301_22 6_51_40_212 6_51_41_212 6_51_41_223 6_51_41_224 4_212 5_2134 5_2124 6_20134 6_20124 6_50_302_21'
    runner.W=WORK;out=WORK/'alg';out.mkdir(parents=True,exist_ok=True)
    subprocess.run(['g++','-O3','-std=c++17',str(S55/'cone55.cpp'),'-o',str(out/'cone')],check=True)
    ws=pending()
    with ProcessPoolExecutor(int(sys.argv[1])) as pool:
        for m in pool.map(runner.alg_job,[(m,ws,'alg',2500) for m in mode_list.split()]):print(m,flush=True)
    (out/'run.json').write_text(json.dumps({'targets':len(ws),'modes':mode_list.split(),'limit':2500}))
if __name__=='__main__':main()
