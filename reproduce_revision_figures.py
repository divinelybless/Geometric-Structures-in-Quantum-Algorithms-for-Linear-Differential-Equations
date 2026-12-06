"""Rebuild the existing manuscript figures (no additional experiments)."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from targeted_filter_study import problem, MIXED
from poisson_reproduce import run
from mesh_cutoff_reproduce import row, main as mesh_main
OUT=Path(__file__).resolve().parent

def write(name, rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def save(fig,name):
    fig.tight_layout();fig.savefig(OUT/name);plt.close(fig)

def main():
    rows,_=run(); mesh_main()
    rr=[r for r in rows if r['tau']==0]; h=np.array([r['h'] for r in rr]);err=np.array([r['discretization_error_L2h'] for r in rr]); slope,intercept=np.polyfit(np.log(h),np.log(err),1)
    fig,ax=plt.subplots(figsize=(6.4,4.2));ax.loglog(h,err,'o-',label=f'Computed error (slope {slope:.3f})');ax.loglog(h,np.exp(intercept)*h**slope,'s--',label='Least-squares fit');ax.loglog(h,err[-1]*(h/h[-1])**2,'^:',label=r'$O(h^2)$ reference');ax.set(xlabel='Mesh spacing $h$',ylabel=r'$\|x_h-u_h^*\|_{2,h}$');ax.grid(alpha=.25);ax.legend();save(fig,'poisson_mesh_convergence_R1.pdf');assert abs(slope-2.021)<.001
    n=255;_,_,_,_,lam,_,_,xcoef,_=problem(n,MIXED); out=[]
    for tau in (0,10,25,50,75,100,150,200,300,400,600,900,1200):
        keep=lam>=tau; coeff=np.where(keep,xcoef,0);weight=float(np.sum(coeff**2)/np.sum(xcoef**2));exists=bool(np.any(coeff));F=weight if exists else None
        out.append(dict(N=n,tau=tau,kappa_ret=lam[-1]/min(lam[keep]),fidelity=F,fs_angle_rad=np.arccos(np.sqrt(np.clip(F,0,1))) if exists else None,discarded_solution_weight=1-weight,retained_solution_weight=weight,observable_error_bound_unit_norm=2*np.sqrt(max(0,1-F)) if exists else None,first_retained_mode=int(np.flatnonzero(keep)[0]+1),normalized_output_exists=exists))
    write('hard_cutoff_parameter_study.csv',out)
    valid=[r for r in out if r['normalized_output_exists']];fig,ax=plt.subplots(figsize=(6.5,4.3));ax.semilogx([r['kappa_ret'] for r in valid],[r['fidelity'] for r in valid],'o-');
    for r in valid:
        if r['tau'] in (0,50,300): ax.annotate(rf'$\tau={r["tau"]}$',(r['kappa_ret'],r['fidelity']),xytext=(5,5),textcoords='offset points',fontsize=8)
    ax.set(xlabel=r'Retained-subspace ratio $\kappa_{\rm ret}$',ylabel='Fidelity',ylim=(-.02,1.04));ax.grid(alpha=.25);save(fig,'hard_cutoff_pareto_R1.pdf')
    fig,ax=plt.subplots(figsize=(6.5,4.3));ax.plot([r['tau'] for r in out],[r['discarded_solution_weight'] for r in out],'o-');ax.set(xlabel=r'Hard cutoff $\tau$',ylabel='Discarded inverse-solution weight',ylim=(-.02,1.04));ax.grid(alpha=.25);save(fig,'hard_cutoff_discarded_weight_R1.pdf')
    ns=np.arange(11,1101); rs=[row(int(n)) for n in ns]; ok=np.array([r['normalized_output_exists'] for r in rs]); fs=np.array([r['maximum_hard_cutoff_fidelity'] for r in rs]);write('mesh_cutoff_parameter_study.csv',[dict(N=r['N'],first_retained_mode=r['first_retained_mode'],Fmax=r['maximum_hard_cutoff_fidelity'],output_exists=r['normalized_output_exists'],kappa_active=r['input_active_condition_number'],threshold=r['lambda_N_over_Gamma']) for r in rs]);assert ns[~ok][0]==946
    fig,ax=plt.subplots(figsize=(6.7,4.3));ax.step(ns[ok],fs[ok],where='post',label='Fidelity (defined)');ax.plot(ns[~ok],np.zeros(sum(~ok)),'x',ms=3,label='Normalized output undefined');ax.axvline(946,ls='--',label='$N=946$');ax.set(xlabel='Interior grid points $N$',ylabel='Maximum hard-cutoff fidelity',ylim=(-.06,1.04));ax.grid(alpha=.25);ax.legend(fontsize=8);save(fig,'mesh_cutoff_fidelity_R1.pdf')
    fig,ax=plt.subplots(figsize=(6.7,4.3));ax.plot(ns,[r['first_retained_mode'] for r in rs],label='First retained mode');ax.axvline(946,ls='--',label='$N=946$');ax.set(xlabel='Interior grid points $N$',ylabel='First retained sine-mode index');ax.grid(alpha=.25);ax.legend();save(fig,'mesh_first_retained_mode_R1.pdf')
    print('PASS: existing convergence, hard-cutoff and critical-mesh figures regenerated; slope',slope)
if __name__=='__main__':main()
