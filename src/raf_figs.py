# -*- coding: utf-8 -*-
"""raf_figs.py — 論文用5図を生成 (docs_raf/figs/)."""
import sys, math, numpy as np
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).parent)); sys.stdout.reconfigure(encoding="utf-8")
import raf_meanfield_cleavage as RV
import raf_meanfield as RI
HERE=Path(__file__).parent; F=HERE.parent/"figures"
ln2=math.log(2)

Ls=[8,12,16,20,26,34,44,56,70]
cc_rev=[RV.critical_c(L) for L in Ls]
cc_irr=[RI.critical_c(L) for L in Ls]

# Fig1: c_c vs L, 可逆 vs 非可逆
plt.figure(figsize=(6,4.2))
plt.plot(Ls,cc_rev,'o-',label='reversible (cleavage)')
plt.plot(Ls,cc_irr,'s--',label='irreversible (ligation only)')
plt.axhline(1-math.sqrt(3)/2,color='gray',ls=':',label=r'irrev. floor $1-\sqrt{3}/2$')
plt.xlabel('polymer length L'); plt.ylabel(r'critical catalysis $c_c$')
plt.title('Reversibility drives the autocatalytic threshold to 0'); plt.legend(); plt.tight_layout()
plt.savefig(F/"fig1_threshold.png",dpi=140); plt.close()

# Fig2: c_c*L vs L → 2ln2
plt.figure(figsize=(6,4.2))
plt.plot(Ls,np.array(cc_rev)*np.array(Ls),'o-',label=r'$c_c\cdot L$ (reversible)')
plt.axhline(2*ln2,color='r',ls='--',label=r'$2\ln 2=\ln 4\approx1.386$')
plt.xlabel('polymer length L'); plt.ylabel(r'$c_c\cdot L$')
plt.title(r'Asymptotic coefficient $\to 2\ln2$ (law $c_c\to 2\ln2/L$)'); plt.legend(); plt.tight_layout()
plt.savefig(F/"fig2_coefficient.png",dpi=140); plt.close()

# Fig3: b普遍性 (既算出値)
bdata={2:[1.4345,1.4120,1.4009],3:[1.4253,1.4079,1.3990],4:[1.4231,1.4071,1.3987],8:[1.4214,1.4071,1.3989]}
Lb=[30,50,80]
plt.figure(figsize=(6,4.2))
for b,v in bdata.items(): plt.plot(Lb,v,'o-',label=f'b={b}')
plt.axhline(2*ln2,color='r',ls='--',label=r'$2\ln2$')
plt.xlabel('L'); plt.ylabel(r'$c_c\cdot L$'); plt.title('Universal across alphabet size b'); plt.legend(); plt.tight_layout()
plt.savefig(F/"fig3_alphabet.png",dpi=140); plt.close()

# Fig4: θ普遍性 c_c*L -> -ln(1-θ)/θ
thetas=[0.3,0.4,0.5,0.6,0.7]; pred=[-math.log(1-t)/t for t in thetas]
meas=[1.2509,1.3102,1.3954,1.5144,1.6861]  # L=120 実測
plt.figure(figsize=(6,4.2))
plt.plot(thetas,pred,'r-',label=r'theory $-\ln(1-\theta)/\theta$')
plt.plot(thetas,meas,'o',label='measured (L=120)')
plt.xlabel(r'threshold level $\theta$'); plt.ylabel(r'$c_c\cdot L$')
plt.title(r'Coefficient $=-\ln(1-\theta)/\theta$; $1/L\to0$ for all $\theta$'); plt.legend(); plt.tight_layout()
plt.savefig(F/"fig4_theta.png",dpi=140); plt.close()

# Fig5: フロント機構 q_k at threshold
def profile(L,c,iters=3000):
    n=np.array([2.0**k for k in range(1,L+1)]);Nt=n.sum();q=np.ones(L)
    for _ in range(iters):
        A=(n*q).sum();g=1-np.exp(-c*A/Nt);qn=q.copy()
        for k in range(3,L+1):
            lig=1.0
            for j in range(1,k):lig*=(1-q[j-1]*q[k-j-1]*g)
            clv=1.0
            for j in range(1,L-k+1):clv*=(1-q[k+j-1]*g)**(2**(j+1))
            qn[k-1]=1-lig*clv
        qn[0]=qn[1]=1.0
        if np.max(np.abs(qn-q))<1e-12:q=qn;break
        q=qn
    return q
L=60;cc=RV.critical_c(L);q=profile(L,cc)
plt.figure(figsize=(6,4.2))
plt.plot(range(1,L+1),q,'o-',ms=3)
plt.axhline(0.5,color='gray',ls=':'); plt.axvline(L,color='r',ls='--',label='longest molecule (front)')
plt.xlabel('molecule length k'); plt.ylabel(r'availability $q_k$')
plt.title('Front at longest molecules: cleavage support→0, ligation only'); plt.legend(); plt.tight_layout()
plt.savefig(F/"fig5_front.png",dpi=140); plt.close()
print("5 figures ->", F)
