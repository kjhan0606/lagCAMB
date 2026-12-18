import numpy as np
from camb.bimond import BIMONDParameters,evaluate_background,BIMONDDomainError
for v in (1.,1.1,1.5):
    for w in (0.,1e-6,-1e-6):
        ref=1.5*np.expm1(0.6)*v*w
        try:
            a=evaluate_background([0.,0.3,0.],[v,v,w],BIMONDParameters(1.,0.3,0.02),zmin=1.e-20,max_condition=1.e30)
            print(v,w,ref,a.z,a.hessian_condition,abs(a.z/ref-1) if ref else 'spurious')
        except BIMONDDomainError as e:
            print(v,w,str(e))
