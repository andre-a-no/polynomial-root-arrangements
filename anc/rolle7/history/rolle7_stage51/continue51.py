from extra import *
from concurrent.futures import ThreadPoolExecutor
if __name__=='__main__':
    A=claims('reflect',True)|claims('fresh',False)|claims('fresh_reverse',True)|claims('fiber',False)
    allw=set(base())-A
    past=set((P/'fiber.targets').read_text().split())
    with ThreadPoolExecutor(2) as pool:
        a=pool.submit(go,'fiber_rest',sorted(allw-past),False,'fiber_chart',19000,51,5)
        b=pool.submit(go,'fiber_reverse',sorted(allw),True,'fiber_chart',22000,52,4)
        a.result();b.result()
