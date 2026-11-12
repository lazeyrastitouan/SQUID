import numpy as np
import matplotlib.pyplot as plt
import matplotlib
import argparse
from void_factors import*
import rate_pfav as rpf
from plot_fancy import plot_upper_limit
from matplotlib.patches import Patch

plt.rc('text', usetex=True)
plt.rc('font', family='serif')

matplotlib.rc('xtick', labelsize=16)
matplotlib.rc('ytick', labelsize=16)

parser = argparse.ArgumentParser()
parser.add_argument('-config', nargs='?', default='ET_2L', type=str, help='ET configuration')
parser.add_argument('-mmin', nargs='?', default=1, type=float, help='PBH mass function minimum mass')
args   = parser.parse_args()
config = args.config 
mmin   = args.mmin

print("ET config: "+config)
print("Mmin: "+str(mmin))

#WHAT TO PLOT
PFAV = False
RATE = False
RXPF = False
VFAC = True

if mmin == 1:
	Rvs = [34.99,45.03,55.01,65.01,75.07,85.01]
	loc = 29.3
elif mmin == 0.5:
	Rvs = [55.01,65.01,75.07,85.01]
	loc = 49.8
else:
	exit("Invalid Mmin")
nr                = len(Rvs)
sigmas            = [0.3,0.6,0.8,1.2]
ns                = len(sigmas)
gal_void_frac     = 0.09
err_gal_void_frac = np.array([0.02,0.035]) 
cdm_void_frac     = 0.15
err_cdm_void_frac = np.array([0.05,0.05])

#prepare figure based on number Rvs
panel_w, panel_h = 4.5, 3.6   # inches per panel
if PFAV:
	fig1, axs1 = plt.subplots(nr,figsize=(panel_w,panel_h*nr),sharex=True, squeeze=False, layout='constrained') #squeeze=False so indexing works even for 1 panel, constrained so panels and suptitle don't overlap
	axs1 = axs1.ravel()
	fig1.suptitle(r''+config+r", $M_{\rm{min}}$ = "+str(mmin)+'$M_\odot$',fontsize=18)
	fout1 = 'Pfav_z0p3_ABH_PBH_BNS_'+config+'_Mmin'+str(mmin)+'.pdf'
if RATE:
	fig2, axs2 = plt.subplots(nr,figsize=(panel_w,panel_h*nr),sharex=True, squeeze=False, layout='constrained')
	axs2 = axs2.ravel()
	fig2.suptitle(r''+config+r", $M_{\rm{min}}$ = "+str(mmin)+'$M_\odot$',fontsize=18)
	fout2 = 'Rate_tot_z0p3_ABH_PBH_BNS_'+config+'_Mmin'+str(mmin)+'.pdf'
if RXPF:
	fig3, axs3 = plt.subplots(nr,figsize=(panel_w,panel_h*nr),sharex=True, squeeze=False, layout='constrained')
	fig3.suptitle(r''+config+r", $M_{\rm{min}}$ = "+str(mmin)+'$M_\odot$',fontsize=18) 
	axs3 = axs3.ravel()
	fout3 = 'Rate_x_Pfav_z0p3_ABH_PBH_BNS_'+config+'_Mmin'+str(mmin)+'.pdf'
if VFAC:
	fig4, axs4 = plt.subplots(nr,figsize=(panel_w,panel_h*nr),sharex=True, squeeze=False, layout='constrained') 
	axs4 = axs4.ravel()
	fig4.suptitle(r''+config+r", $M_{\rm{min}}$ = "+str(mmin)+'$M_\odot$',fontsize=18)
	fout4 = 'Void_factors_z0p3_Astro_PBH_Mmin'+str(mmin)+'.pdf'

for ir, Rv in enumerate(Rvs):
	#void filling factor, same for all components
	fill     = np.load('volume_filling_observed_z03.npz')
	mask     = any(isclose(fill['R'][:,None],Rv,atol=0.003),axis=1)
	if len(fill['R'][mask]) > 1:
		exit("Your tolerance for 'R' in the filling factor is too large and you have more 'R' values than void radii)")
	vfill    = fill['fv_of_R'][mask]
	errvfill = fill['err_fv_of_R'][mask]

	#CDFS
	cdf_gal      = np.loadtxt('CDFs/Rv_CDF_'+str(float(Rv))+'_HamDM_SutDM_SutH_RicDM_RicGal.txt',usecols=(0,3)).T
	cdf_gal_obs  = np.loadtxt("CDFs/Rv_CDF_"+str(float(Rv))+"_HamDM_SutDM_SutH_RicDM_RicGal.txt",usecols=(0,5)).T
	cdf_dm       = np.loadtxt("CDFs/Rv_CDF_"+str(float(Rv))+"_HamDM_SutDM_SutH_RicDM_RicGal.txt",usecols=(0,1)).T

	if VFAC:
		vfac_dm      = RinV(1, cdm_void_frac, cdf_dm[1], vfill)
		err_vfac_dm  = err_RinV(1, cdm_void_frac,cdf_dm[1], vfill, np.array([0.,0.]), err_cdm_void_frac, errvfill)
		vfac_obs     = RinV(1, gal_void_frac, cdf_gal_obs[1], vfill)
		err_vfac_obs = err_RinV(1, gal_void_frac,cdf_gal_obs[1], vfill, np.array([0.,0.]), err_gal_void_frac, errvfill)
		vfac_sim     = RinV(1, gal_void_frac, cdf_gal[1], vfill)
		err_vfac_sim = err_RinV(1, gal_void_frac,cdf_gal[1], vfill, np.array([0.,0.]), err_gal_void_frac, errvfill)
		#plot
		axs4[ir].fill_between(cdf_gal[0], vfac_sim+err_vfac_sim[1], vfac_sim-err_vfac_sim[0], color='blue', alpha=0.5, label=r'Astro sim')
		axs4[ir].fill_between(cdf_gal[0], vfac_obs+err_vfac_obs[1], vfac_obs-err_vfac_obs[0], color='cornflowerblue', alpha=0.5, label=r'Astro obs')
		axs4[ir].fill_between(cdf_dm[0], vfac_dm+err_vfac_dm[1], vfac_dm-err_vfac_dm[0], color='red', alpha=0.5, label=r'PBH')
		iloc = find_nearest(loc/Rv,cdf_dm[0])
		axs4[ir].plot([loc/Rv,loc/Rv], [vfac_sim[iloc]+err_vfac_sim[1,iloc], vfac_sim[iloc]-err_vfac_sim[0,iloc]],'k-')
		axs4[ir].plot([loc/Rv,loc/Rv], [vfac_obs[iloc]+err_vfac_obs[1,iloc], vfac_obs[iloc]-err_vfac_obs[0,iloc]],'k-')
		axs4[ir].plot([loc/Rv,loc/Rv], [vfac_dm[iloc]+err_vfac_dm[1,iloc], vfac_dm[iloc]-err_vfac_dm[0,iloc]],'k-')

		if ir == 0:
			axs4[ir].legend(loc='lower right',frameon=False,fontsize=13)
		if ir == nr-1:
                        axs4[ir].set_xlabel(r'$r/R_v$', fontsize=18)
		axs4[ir].set_ylabel(r'CDF $\times$ $V_{\textrm{frac}}$ $\times$ $f_v$',fontsize=18,labelpad=15)
		axs4[ir].set_yscale('log')
		axs4[ir].set_xlim(0,1)
	if PFAV:
		pf_abh, pf_up, pf_down = np.empty(ns), np.empty(ns), np.empty(ns)
		pf_bns_up = np.empty(ns)
		pf_pbh    = np.empty(ns)
		for ids, sigma in enumerate(sigmas):
			#ABH
			pf_abh[ids]    = rpf.pfav(sigma=sigma, m_min=mmin, network=config, channel='BBH',rate_case='median')(Rv)
			pf_up[ids]     = rpf.pfav(sigma=sigma, m_min=mmin, network=config, channel='BBH',rate_case='hi')(Rv)
			pf_down[ids]   = rpf.pfav(sigma=sigma, m_min=mmin, network=config, channel='BBH',rate_case='lo')(Rv)
			#BNS
			pf_bns_up[ids] = rpf.pfav(sigma=sigma, m_min=mmin, network=config, channel='BNS',rate_case='hi')(Rv)
			#EARLY PBH
			pf_pbh[ids]    = rpf.pfav(sigma=sigma, m_min=mmin, network=config, channel='PBH')(Rv)
		err_pf_abh = np.array([pf_abh - pf_down, pf_up - pf_abh])
		#plot
		axs1[ir].plot(sigmas, pf_pbh, 'ro', label=r'PBH')
		axs1[ir].plot(sigmas, pf_abh, 'bo', label=r'ABH')
		axs1[ir].errorbar(sigmas, pf_abh,xerr=0.0,yerr=err_pf_abh,fmt='bo')
		plot_upper_limit(axs1[ir], sigmas, pf_bns_up, 'green', r'BNS sim',marker='o')
		if ir == 0:
			axs1[ir].legend(loc='lower left',frameon=False,fontsize=13)
		if ir == nr-1:
			axs1[ir].set_xlabel(r'$\sigma$', fontsize=18)
		axs1[ir].set_ylabel(r'$P_{\textrm{fav}}$',fontsize=18,labelpad=15)
		axs1[ir].set_yscale('log')
	if RATE:
		rate_abh, rate_up, rate_down = np.empty(ns), np.empty(ns), np.empty(ns)
		rate_bns_up = np.empty(ns)
		rate_pbh = np.empty(ns)
		for ids, sigma in enumerate(sigmas):
			#ABH
			rate_abh[ids]    = rpf.rate(sigma=sigma, m_min=mmin, network=config, channel='BBH',rate_case='median')(Rv)
			rate_up[ids]     = rpf.rate(sigma=sigma, m_min=mmin, network=config, channel='BBH',rate_case='hi')(Rv)
			rate_down[ids]   = rpf.rate(sigma=sigma, m_min=mmin, network=config, channel='BBH',rate_case='lo')(Rv)
			#BNS
			rate_bns_up[ids] = rpf.rate(sigma=sigma, m_min=mmin, network=config, channel='BNS',rate_case='hi')(Rv)
			#EARLY PBH
			rate_pbh[ids]    = rpf.rate(sigma=sigma, m_min=mmin, network=config, channel='PBH')(Rv)			
		err_rate_abh = np.array([rate_abh - rate_down, rate_up - rate_abh])
		#plot
		axs2[ir].plot(sigmas, rate_pbh, 'ro', label=r'PBH')
		axs2[ir].plot(sigmas, rate_abh, 'bo', label=r'ABH')
		axs2[ir].errorbar(sigmas, rate_abh,xerr=0.0,yerr=err_rate_abh,fmt='bo')
		plot_upper_limit(axs2[ir], sigmas, rate_bns_up, 'green', r'BNS sim',marker='o')
		if ir == 0:
			axs2[ir].legend(loc='lower left',frameon=False,fontsize=13)
		if ir == nr-1:
			axs2[ir].set_xlabel(r'$\sigma$', fontsize=18)
		axs2[ir].set_ylabel(r'$\mathcal{R}_{\textrm{tot}}$ [Gpc$^{-3}$ yr$^{-1}$]',fontsize=18,labelpad=15)
		axs2[ir].set_yscale('log')
	if RXPF:
		rpf_abh, rpf_up, rpf_down = np.empty(ns), np.empty(ns), np.empty(ns)
		rpf_bns_up = np.empty(ns)
		rpf_pbh    = np.empty(ns)
		for ids, sigma in enumerate(sigmas):
			#ABH
			rpf_abh[ids]    = rpf.rate_pfav(sigma=sigma, m_min=mmin, network=config, channel='BBH',rate_case='median')(Rv)
			rpf_up[ids]     = rpf.rate_pfav(sigma=sigma, m_min=mmin, network=config, channel='BBH',rate_case='hi')(Rv)
			rpf_down[ids]   = rpf.rate_pfav(sigma=sigma, m_min=mmin, network=config, channel='BBH',rate_case='lo')(Rv)
			#BNS
			rpf_bns_up[ids] = rpf.rate_pfav(sigma=sigma, m_min=mmin, network=config, channel='BNS',rate_case='hi')(Rv)
			#EARLY PBH
			rpf_pbh[ids]    = rpf.rate_pfav(sigma=sigma, m_min=mmin, network=config, channel='PBH')(Rv)
		err_rpf_abh = np.array([rpf_abh - rpf_down, rpf_up - rpf_abh])
		#plot
		axs3[ir].plot(sigmas, rpf_pbh, 'ro', label=r'PBH')
		axs3[ir].plot(sigmas, rpf_abh, 'bo', label=r'ABH')
		axs3[ir].errorbar(sigmas, rpf_abh,xerr=0.0,yerr=err_rpf_abh,fmt='bo')
		plot_upper_limit(axs3[ir], sigmas, rpf_bns_up, 'green', r'BNS sim',marker='o')
		if ir == 0:
			axs3[ir].legend(loc='lower left',frameon=False,fontsize=13)
		if ir == nr-1:
			axs3[ir].set_xlabel(r'$\sigma$', fontsize=18)
		axs3[ir].set_ylabel(r'$\mathcal{R}_{\textrm{tot}} \times P_{\textrm{fav}}$  [Gpc$^{-3}$ yr$^{-1}$]',fontsize=18,labelpad=15)
		axs3[ir].set_yscale('log')
		
		#ymin, ymax = axs[ir,ids].get_ylim()
		#ax.text(0.05,0.86,r'$R_v=$ '+str(round(Rv))+' Mpc/$h$',transform=ax.transAxes,fontsize=13,va='top', ha='left')
if PFAV:
	print("Saving figure to " + fout1)
	fig1.savefig(fout1,bbox_inches='tight')
if RATE:
	print("Saving figure to " + fout2)
	fig2.savefig(fout2,bbox_inches='tight')
if RXPF:
	print("Saving figure to " + fout3)
	fig3.savefig(fout3,bbox_inches='tight')
if VFAC:
	print("Saving figure to " + fout4)
	fig4.savefig(fout4,bbox_inches='tight')	
plt.show()
