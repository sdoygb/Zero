import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
src=json.load(open('/Users/oygb/Downloads/Zero/_staging/推导/zero_p_shot_gain_decomposable_20261224.json'))
rows=src['rows']; M=np.array([r['M'] for r in rows]); snr=np.array([r['mean_emp_snr2'] for r in rows])
fig,axs=plt.subplots(1,2,figsize=(7.2,2.7))
ax=axs[0]
ax.loglog(M,snr,'o-',lw=1.5,ms=5,label=r'empirical mean SNR$^2$')
ax.loglog(M,snr[0]*(M/M[0]),'--',lw=1,label=r'slope $1$ guide')
ax.set_xlabel(r'$M$ (copies)'); ax.set_ylabel(r'mean SNR$^2$ at $S=30$'); ax.set_title('(a) fixed total shots'); ax.grid(True,which='both',alpha=.25); ax.legend(fontsize=8)
ax=axs[1]
dft=30/M; sym=21.75/M
ax.loglog(M,dft,'s-',lw=1.5,ms=4,label=r'DFT $30/M$')
ax.loglog(M,sym,'^-',lw=1.5,ms=4,label=r'symmetric $21.75/M$')
ax.set_xlabel(r'$M$ (copies)'); ax.set_ylabel(r'shot threshold $S_{\rm thr}$'); ax.set_title('(b) threshold scaling'); ax.grid(True,which='both',alpha=.25); ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig('/Users/oygb/Downloads/Zero/papers/shot_gain_short/fig_shot_gain.pdf'); plt.savefig('/Users/oygb/Downloads/Zero/papers/shot_gain_short/fig_shot_gain.png',dpi=160)
