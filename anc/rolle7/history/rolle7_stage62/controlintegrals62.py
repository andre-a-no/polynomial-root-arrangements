"""Cross-check native exact corner integrals by rational integration of monomials."""
from fractions import Fraction as F
from pathlib import Path
import tempfile,subprocess,ctypes,random,json
def run():
    rng=random.Random(6262);count=0;ip=ctypes.POINTER(ctypes.c_int);lp=ctypes.POINTER(ctypes.c_longlong)
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/'control.so'
        subprocess.run(['g++','-std=c++17','-DROLLE62_EXACT','-DROLLE62_CORNER_CONTROL','-O2','-fPIC','-shared',Path(__file__).with_name('windows62.cpp'),'-o',path],check=True)
        lib=ctypes.CDLL(str(path));native=lib.checkCornerValue;native.argtypes=[ip,ip,ctypes.c_int,ctypes.c_int,lp];native.restype=ctypes.c_int
        for n in range(2,7):
            for j in range(120):
                kinds=[rng.randrange(3) for _ in range(n)]
                vals=[rng.choice([0,1024,rng.randint(1,1023)]) for _ in range(n)]
                signed=rng.choice((-1,1));coef=[F(signed)]
                for k,v in zip(kinds,vals):
                    t=F(v,1024)
                    constant,linear=[(-t,1),(t,1-t),(1,-t)][k]
                    new=[F(0)]*(len(coef)+1)
                    for i,c in enumerate(coef):new[i]+=c*constant;new[i+1]+=c*linear
                    coef=new
                exact=sum(c/(i+1) for i,c in enumerate(coef))
                digits=(ctypes.c_longlong*5)();ints=ctypes.c_int*n
                assert native(ints(*kinds),ints(*vals),n,signed,digits)
                result=digits[0]*sum(v*10**(9*i) for i,v in enumerate(digits[1:]))
                assert exact==F(result,5040*1024**n);count+=1
    return dict(integrals_checked=count,maximum_degree=6,mismatches=0)
if __name__=='__main__':print(json.dumps(run()),flush=True)
