"""Cross-check selected exclusions with the old interval test in reflected coordinates."""
import concurrent.futures,gzip,hashlib,json,sys,subprocess,tempfile,zipfile
from pathlib import Path
from prev_restore44 import signature
R=Path(__file__).resolve().parent
def run():
    archive=R/'stage45.zip'
    if not archive.exists():archive=R.parent/'Rolle_words_degree7_stage45_checkpoint.zip'
    with zipfile.ZipFile(archive) as z:source=z.read('rolle7_stage45/replay.cpp').decode()
    source=source.replace('std::min(decode(w),decode(reverse))','std::max(decode(w),decode(reverse))')
    source=source.replace('constexpr int scale=', 'long long sampleCap=0;\nconstexpr int scale=').replace('check(argc==5,','check(argc==6,').replace('int depth=std::stoi(argv[2]);check(depth>=0','sampleCap=std::stoll(argv[5]);int depth=std::stoi(argv[2]);check(depth>=0')
    source=source.replace('        boxes++;','''        if(boxes>=sampleCap){for(int i:ids)reached[i]=true;return;}
        boxes++;''')
    cases=(R/'results/orthogonal_targets.txt').read_text().splitlines()
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp);cc=tmp/'old.cpp';cc.write_text(source)
        binary=tmp/'old';subprocess.run(['g++','-O3','-std=c++17',cc,'-o',binary],check=True)
        def one(w):
            t,m=max(signature(w),signature(w[::-1]));p=tmp/(w+'.plan');out=tmp/(w+'.out')
            p.write_text(f'{t} {w} {m}\n');trials=[]
            for dep,cap in [(58,1000000),(60,6000000)]:
                r=subprocess.run([binary,p,str(dep),out,'independent',str(cap)],check=True,capture_output=True,text=True)
                result=out.read_text().splitlines();assert result in ([],[w])
                trials.append({'depth':dep,'cap':cap,'nodes':int(r.stderr.split()[-1]),'confirmed':bool(result)})
                if result:break
            return {'word':w,'confirmed_with_old_test':bool(result),'trials':trials}
        with concurrent.futures.ThreadPoolExecutor(4) as pool:records=list(pool.map(one,cases))
    return {'first_pass_confirmed':sum(r['trials'][0]['confirmed'] for r in records),'first_cap':1000000,'second_cap':6000000,'orientation':'opposite','confirmed':sum(r['confirmed_with_old_test'] for r in records),'total':len(records),'records':records}
if __name__=='__main__':
    data=run();(R/'results/orthogonal.json').write_text(json.dumps(data,indent=2)+'\n');print(data['confirmed'],'/',data['total'],flush=True)
