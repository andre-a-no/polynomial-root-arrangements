from base52 import *
# Canonical-word count is taken only once, in this order.
MODES={'lin_region':('linear','regional',False),'lin_harm':('linear','harm',False),'lin_mom':('linear','mom',False),
       'region':('chart','regional',False),'reg_rev':('chart','regional',True),'fine_a':('fine','old',False),'fine_reg':('fine','regional',True),
       'harm_a':('chart','harm',False),'mom_a':('chart','mom',False),'mom_b':('chart','mom',True),'bracket_a':('full','bracket',False),'bracket_b':('full','bracket',True),'cross':('cross4','regional',True),'cross_extra':('cross4','regional',False)}
def compressed(ws):return gzip.compress(''.join(w+'\n' for w in sorted(ws)).encode(),mtime=0)
