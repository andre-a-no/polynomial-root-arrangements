"""Subtract an explicitly verified ledger or a provisional discovery pass."""
from pathlib import Path
import gzip,sys
source,removed,output=map(Path,sys.argv[1:])
rows=(gzip.open(source,'rt').read() if source.suffix=='.gz' else source.read_text()).splitlines()
done=set(removed.read_text().splitlines())
assert len(set(rows))==len(rows) and done<=set(rows)
output.write_text(''.join(w+'\n' for w in rows if w not in done))
