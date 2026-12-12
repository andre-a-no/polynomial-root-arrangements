"""Certified signs of a direction on two complementary rays and the interval between anchors."""

from math import comb,factorial
from functools import lru_cache

def sign(x):return (x>0)-(x<0)
def halve(row):
    n=len(row)-1;layers=[row]
    for j in range(n):layers.append([a+b for a,b in zip(layers[-1],layers[-1][1:])])
    return ([v[0]<<(n-i) for i,v in enumerate(layers)], [v[-1]<<i for i,v in enumerate(layers[::-1])])
def one_sign(row,depth=5):
    if min(row)>=0:return 1 if max(row)>0 else 0
    if max(row)<=0:return -1
    if depth==0 or row[0]*row[-1]<0:return 0
    a,b=halve(row)
    if a[-1]==0:return 0
    x=one_sign(a,depth-1)
    return x if x and one_sign(b,depth-1)==x else 0
