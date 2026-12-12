from shapes58 import *
def make_drop(path):
    ans=[];table={};unique=set()
    for z in polynomials():
        if len(z)!=8:continue
        row=records(z,-1);key=tuple(row)
        if key in unique:continue
        unique.add(key);name=f'D{len(ans)}';table[name]=[list(z),-1];ans.append(' '.join(map(str,[name,7,*row])))
    (path/'drop.dat').write_text('\n'.join(ans)+'\n');(path/'drop.json').write_text(json.dumps(table))
if __name__=='__main__':make_drop(Path(__file__).resolve().parent.parent/'w58')
