from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,time
p=Path(__file__).resolve().parent
def run(i):
    f=p/'numeric'/f'center{i}.txt'
    while not (p/'numeric'/f'height_center{i}.hits').exists():time.sleep(2)
    for name in ('fiber_target49','quadratic49'):
        subprocess.run([p/name,f,p/'numeric'/f'height_{name}_center{i}.hits'],check=True)
with ThreadPoolExecutor(5)as pool:list(pool.map(run,range(5)))
