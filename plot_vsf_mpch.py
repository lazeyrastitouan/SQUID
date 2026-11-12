import matplotlib.pyplot as plt
from numpy import*
from astropy import cosmology
import astropy.units as u
import matplotlib
import argparse
import sys
import astropy 
from plot_fancy import plot_upper_limit_x

plt.rc('text', usetex=True)
plt.rc('font', family='serif')

matplotlib.rc('xtick', labelsize=16)
matplotlib.rc('ytick', labelsize=16)

def deg2mpch(thetasq, z , dA):
	'''
	Convert circular area in degree square to radius in mpc/h 
	Parameters: 
	thetasq : area in degree square
	z       : redshift
	da      : angular diameter distance
	'''
	theta = sqrt(thetasq/pi) #in degrees
	theta = theta * pi/180.  #in radians
	return  theta * dA * (1.+z) * h

zlo = 0.3
h   = 0.6831
#BOSS DR12 cosmology w/ voids parameters (Contarini et al. 2022)
cosmo  = cosmology.Planck18.clone(H0=100.*h, Om0=0.29)
cosmo.meta['sigma8']=0.79
print(cosmo)
print(cosmo.meta)

d_A03 = cosmo.angular_diameter_distance(zlo) #Mpc
cat03 = loadtxt("R_Nvoids_sNvoids_BOSSDR12_zlo_cumul.dat").T
dr11  = loadtxt("R_Nvoids_sNvoids_BOSSDR11_LOWZ_cumul.dat").T
R03   = cat03[0] #cMpc/h
R11   = dr11[0] #cmpc/h

#Merger localisation from ET projection
#z=0.3
zfix03            = '03'
tab11            = deg2mpch(array([9.1]),zlo,d_A03.value) #mpc/h
localisation11   = array([mean(tab11)]*2)
errdl11          = array([35./(1.+zlo),35./(1.+zlo)]) 
tab0505          = deg2mpch(array([28.4]),zlo,d_A03.value) #mpc/h
localisation0505 = array([tab0505[0]]*2)
errdl0505        = array([63./(1.+zlo),63./(1.+zlo)])
print("1-1Msun:\n Localisation = "+str(localisation11[0])+"Mpch/h, err(dL) = "+str(errdl11[0])+"Mpch/h")
print("0.5-0.5Msun:\n Localisation = "+str(localisation0505[0])+"Mpch/h, err(dL) = "+str(errdl0505[0])+"Mpch/h")

#We want to plot the largest of the two as it is what really determines the localisation
lim1  = array([max(localisation11[0],errdl11[0])]*2)
lim05 = array([max(localisation0505[0],errdl0505[0])]*2)

#prepare figure
fig, ax = plt.subplots()
ax.set_yscale('log')
ax.set_xlabel(r'$R_v$ [Mpc/$h$]', fontsize=17)
ax.set_ylabel(r'$N_{\textrm{voids}} \,(> R_v)$',fontsize = 17)
plot_upper_limit_x(ax,array([0,1e9]),lim1,'black',label=r'$\sigma_{d_L}$ 1-1 $M_\odot$',ls='--',marker='',scale='linear',fade=None, alpha0=0.5, nlayers=30)
plot_upper_limit_x(ax,array([0,1e9]),lim05,'grey',label=r'$\sigma_{d_L}$0.5-0.5 $M_\odot$',ls=':',marker='',scale='linear',fade=None, alpha0=0.5, nlayers=30)
ax.text(7,1,r'$z=0.3$', fontsize=14)

ax.set_ylim(0.7,5000.)
ax.set_xlim(5,100)
ax.plot(R11,dr11[1],marker='o',ls='--',color='blue',label=r'BOSS DR11')
ax.errorbar(R11,dr11[1],xerr=0.0,yerr=dr11[2],ls='--',fmt='bo')
ax.plot(R03,cat03[1],marker='o',ls='--',color='teal',label=r'BOSS DR12')
ax.errorbar(R03,cat03[1],xerr=0.0,yerr=cat03[2],ls='--',marker='o',fmt='teal')

#finalise and save figure
#plt.plot(localisation9003,[1e-1,1e5],color='k',ls='--',label=r'1-1 $M_\odot$ 90\% loc.')
#plt.plot(localisation0505,[1e-1,1e5],color='grey',ls=':',label=r'0.5-0.5 $M_\odot$ 90\% loc.')
ax.legend(loc='upper right',ncol=1, prop={'size':11}, frameon=False)
plt.savefig("Nvoids_of_R_detection_area_mpc_z0p3.pdf",bbox_inches='tight')
plt.show()
