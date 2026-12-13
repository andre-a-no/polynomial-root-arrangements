"""Exact union of independent realization files with complete provenance.

A repeated word across distinct files is allowed only after every certificate
passes both orientations. Duplicates within a file and classification conflicts
are errors. The first listed valid source supplies the consolidated witness.
"""
from pathlib import Path
import gzip,hashlib,json
from rolle7.words import validate_word
from rolle7.witnesses import verify_witness
from stage19_code_strict_verify import _unique_object

def certificate_sha256(certificate):
    return hashlib.sha256(json.dumps(certificate,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def reflect(certificate):
    result=dict(certificate)
    result['boundaries']=[-x for x in reversed(certificate['boundaries'])]
    if 'roots' in certificate:result['roots']=[-x for x in reversed(certificate['roots'])]
    else:result['coefficients']=[(-1)**i*a for i,a in enumerate(certificate['coefficients'])]
    return result

def collect(root,sources,*,residual,known=(),excluded=()):
    if not __debug__:raise RuntimeError('Use Python without -O/-OO')
    root=Path(root).resolve();known=set(known);excluded=set(excluded);residual=set(residual)
    assert isinstance(sources,list) and sources,'at least one realization source required'
    seen_files=set();seen_paths=set();seen_inodes=set();witnesses={};members={};source_rows=[];incidences=0
    for source in sources:
        assert isinstance(source,dict)
        name=source['file'];digest=source['sha256']
        assert type(name) is str and name and type(digest) is str and len(digest)==64
        relative=Path(name);assert not relative.is_absolute() and '..' not in relative.parts
        path=(root/relative).resolve();assert path.is_relative_to(root)
        assert name not in seen_files,'duplicate realization source';seen_files.add(name)
        assert path not in seen_paths,'aliased realization source';seen_paths.add(path)
        stat=path.stat();identity=(stat.st_dev,stat.st_ino)
        assert identity not in seen_inodes,'duplicate physical realization source';seen_inodes.add(identity)
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest,'realization source SHA mismatch'
        seen_words=set();opener=gzip.open if path.suffix=='.gz' else open
        with opener(path,'rt') as stream:
            for number,line in enumerate(stream,1):
                row=json.loads(line,object_pairs_hook=_unique_object)
                assert type(row) is dict and set(row)=={'word','certificate'},'invalid witness row'
                word,certificate=row['word'],row['certificate']
                assert type(word) is str and type(certificate) is dict
                validate_word(word,7);validate_word(word[::-1],7)
                assert word<word[::-1],'witness must be canonical'
                assert word not in seen_words,'duplicate word within realization source';seen_words.add(word)
                assert word in residual and word not in known,'witness is not a novel residual member'
                assert word not in excluded,'realization/exclusion conflict'
                # Verify BEFORE deduplication: an invalid repeated witness cannot hide.
                verify_witness(word,certificate,7);verify_witness(word[::-1],reflect(certificate),7)
                item={'file':name,'line':number,'certificate_sha256':certificate_sha256(certificate)}
                if word not in witnesses:witnesses[word]=certificate;members[word]=[]
                members[word].append(item);incidences+=1
        source_rows.append({'file':name,'sha256':digest,'canonical_witnesses':len(seen_words),'oriented_witnesses':2*len(seen_words)})
    provenance=[{'word':word,'preferred':members[word][0],'supporting_witnesses':members[word]} for word in sorted(witnesses)]
    return {'witnesses':witnesses,'provenance':provenance,'sources':source_rows,
            'certificate_incidences':incidences,'duplicate_certificates':incidences-len(witnesses)}
