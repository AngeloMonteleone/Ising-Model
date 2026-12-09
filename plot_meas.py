import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

#DESCRIPTION: this code is used to plot the data for different thermodynamic quantities, as well as for the universal scaling functions

#prepare plots
#magnetization
fig,ax = plt.subplots()
ax.set_xlabel("T")
ax.set_ylabel("m")

#internal energy
figu,axu = plt.subplots()
axu.set_xlabel("T")
axu.set_ylabel("u")

#specific heat
figc,axc = plt.subplots()
axc.set_xlabel("T")
axc.set_ylabel(r'$c_v$')

#susceptibility
fig_chi,ax_chi = plt.subplots()
ax_chi.set_xlabel("T")
ax_chi.set_ylabel(r'$\chi$')

#scaling function for susceptibility
fig_univ_chi, ax_univ_chi = plt.subplots()
ax_univ_chi.set_xlabel(r'$tL^{\frac{1}{\nu}}$')
ax_univ_chi.set_ylabel(r'$\chi L^{\frac{-\gamma}{\nu}}$')

#scaling function for magnetization
fig_univ_m, ax_univ_m = plt.subplots()
ax_univ_m.set_xlabel(r'$tL^{\frac{1}{\nu}}$')
ax_univ_m.set_ylabel(r'$mL^{\frac{\beta}{\nu}}$')

#scaling function for specific heat
fig_univ_c, ax_univ_c = plt.subplots()
ax_univ_c.set_xlabel(r'$tL^{\frac{1}{\nu}}$')
ax_univ_c.set_ylabel(r'$C_vL^{\frac{-\alpha}{\nu}}$')

#true values of the critical exponents
beta = 0.125
alpha = 0
nu = 1
nu_error = 0.154 
gamma = 1.75

Tc = 2.269
T_crits = []

meas=300
mc = 20

#different lattice sizes used in the simulations
L_data = [4,8,16,32,64]

for L in L_data:
    T = []
    m = []
    dm = []
    u = []
    du = []
    c = []
    dc = []
    chi = []
    d_chi = []
    x_univ_chi = []
    y_univ_chi = []
    y_univ_m = []
    y_univ_c = []
    N=L**2
    with open("data_{}_{}/testdata_{}.txt".format(mc,meas,L)) as f:
        for line in f:
            T.append(float(line.split()[0]))
            m.append(float(line.split()[1]))
            dm.append(float(line.split()[2]))
            u.append(float(line.split()[3])/N)
            du.append(float(line.split()[4])/N)
            c.append(float(line.split()[5])/N)
            dc.append(float(line.split()[6])*2.0/N)
            chi.append(float(line.split()[7]))
            d_chi.append(float(line.split()[8])*2.0)
            t = T[-1]/Tc - 1.0

            x_univ_chi.append(t*(L**(1.0/nu)))
            y_univ_chi.append(chi[-1]*(L**(-gamma/nu)))

            y_univ_m.append(m[-1]*(L**(beta/nu)))
            y_univ_c.append(c[-1]*(L**(alpha/nu)))
            
    if L in [4,8,16,32,64]:
        ax.scatter(T,m,marker='o',s=10,label="L={}".format(L),edgecolor='black')
        ax.errorbar(T,m,yerr=dm,ls='none')
        axu.scatter(T,u,marker='o',s=10,label="L={}".format(L),edgecolor='black')
        axu.errorbar(T,u,yerr=du,ls='none')
        axc.scatter(T,c,marker='o',s=10,label="L={}".format(L),edgecolor='black')
        axc.errorbar(T,c,yerr=dc,ls='none')
        ax_chi.scatter(T,chi,marker='o',s=10,label="L={}".format(L),edgecolor='black')
        ax_chi.errorbar(T,chi,d_chi,ls='none')

    max_chi =max(chi)
    max_index = chi.index(max_chi)
    T_crits.append(T[max_index])
    print("chi_max={}, at T={}".format(max_chi,T[max_index]))

    ax_univ_chi.scatter(x_univ_chi,y_univ_chi,marker='o',s=10,label="L={}".format(L),edgecolor='black')
    ax_univ_m.scatter(x_univ_chi,y_univ_m,marker='o',s=10,label="L={}".format(L),edgecolor='black')
    ax_univ_c.scatter(x_univ_chi,y_univ_c,marker='o',s=10,label="L={}".format(L),edgecolor='black')

for a in [ax,axu,axc,ax_chi,ax_univ_chi,ax_univ_m,ax_univ_c]:
    # a.set_xlim(0.3,5)
    a.set_title("L={}, meas={}, mc={}".format(L,meas,mc))
    # a.set_title("meas={}, mc={}".format(meas,mc))
    # a.vlines(2.269,a.get_ylim()[0],a.get_ylim()[1],linestyle="dotted", color="black")
    a.legend()
    a.grid()

plt.show()