import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

# fig,ax = plt.subplots()
# ax.set_xlabel("T")
# ax.set_ylabel("m")

# figu,axu = plt.subplots()
# axu.set_xlabel("T")
# axu.set_ylabel("u")

figc,axc = plt.subplots()
axc.set_xlabel("T")
axc.set_ylabel(r'$c_v$')

# fig_chi,ax_chi = plt.subplots()
# ax_chi.set_xlabel("T")
# ax_chi.set_ylabel(r'$\chi$')

# fig_univ_chi, ax_univ_chi = plt.subplots()
# ax_univ_chi.set_xlabel(r'$tL^{\frac{1}{\nu}}$')
# ax_univ_chi.set_ylabel(r'$\chi L^{\frac{-\gamma}{\nu}}$')

# fig_univ_m, ax_univ_m = plt.subplots()
# ax_univ_m.set_xlabel(r'$tL^{\frac{1}{\nu}}$')
# ax_univ_m.set_ylabel(r'$mL^{\frac{\beta}{\nu}}$')

# fig_univ_c, ax_univ_c = plt.subplots()
# ax_univ_c.set_xlabel(r'$tL^{\frac{1}{\nu}}$')
# ax_univ_c.set_ylabel(r'$C_vL^{\frac{-\alpha}{\nu}}$')

beta = 0.125
alpha = 0
nu = 1
nu_error = 0.154 
gamma = 1.75
Tc = 2.269
T_crits = []

meas=300
mc = 20
# L_data = [4,6,8,10,10,12,14,16,32,48,64]
L_data = [4,8,16,32,64]
# L_data = [6,8,10,16,32,64]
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
            #NOTA: nella suscettibilità non sto dividendo per N e dovrebbe essere corretto, ma verifica
            chi.append(float(line.split()[7]))
            d_chi.append(float(line.split()[8])*2.0)
            t = T[-1]/Tc - 1.0
            # nu_universal = nu-nu_error
            x_univ_chi.append(t*(L**(1.0/nu)))
            y_univ_chi.append(chi[-1]*(L**(-gamma/nu)))

            y_univ_m.append(m[-1]*(L**(beta/nu)))
            y_univ_c.append(c[-1]*(L**(alpha/nu)))
            
    if L in [4,8,16,32,64]:
    #     ax.scatter(T,m,marker='o',s=10,label="L={}".format(L),edgecolor='black')
    #     ax.errorbar(T,m,yerr=dm,ls='none')
    #     axu.scatter(T,u,marker='o',s=10,label="L={}".format(L),edgecolor='black')
    #     axu.errorbar(T,u,yerr=du,ls='none')
        axc.scatter(T,c,marker='o',s=10,label="L={}".format(L),edgecolor='black')
        axc.errorbar(T,c,yerr=dc,ls='none')
    #     ax_chi.scatter(T,chi,marker='o',s=10,label="L={}".format(L),edgecolor='black')
    #     ax_chi.errorbar(T,chi,d_chi,ls='none')

    max_chi =max(chi)
    max_index = chi.index(max_chi)
    T_crits.append(T[max_index])
    print("chi_max={}, at T={}".format(max_chi,T[max_index]))

    # ax_univ_chi.scatter(x_univ_chi,y_univ_chi,marker='o',s=10,label="L={}".format(L),edgecolor='black')
    # ax_univ_m.scatter(x_univ_chi,y_univ_m,marker='o',s=10,label="L={}".format(L),edgecolor='black')
    # ax_univ_c.scatter(x_univ_chi,y_univ_c,marker='o',s=10,label="L={}".format(L),edgecolor='black')

# axes = [ax,axu,axc,ax_chi]
# axes = [ax_univ_chi,ax_univ_m,ax_univ_c]
# axes = [ax_univ_chi]
axes = [axc]
for a in axes:
    # a.set_xlim(0.3,5)
    a.set_title("L={}, meas={}, mc={}".format(L,meas,mc))
    # a.set_title("meas={}, mc={}".format(meas,mc))
    a.vlines(2.269,a.get_ylim()[0],a.get_ylim()[1],linestyle="dotted", color="black")
    a.legend()
    a.grid()

plt.show()

fig_crit,ax_crit = plt.subplots()
L_errors = [0.05,0.05,0.05,0.05,0.05,0.05]

# L_errors = [0.1,0.1,0.1,0.1,0.1,0.005,0.005,0.005,0.005,0.005,0.005]
# L_errors = [0.005,0.005,0.005,0.005,0.005]

fit_data = [1.0/el for el in L_data]
# ax_crit.scatter([1.0/el for el in [8,10,12,14,16,32]],T_crits[2:],edgecolor='black')
ax_crit.errorbar(fit_data,T_crits,yerr=L_errors,markeredgecolor='black',marker='o',markersize=3)
# coef = np.polyfit([1.0/el for el in [10,12,14,16,32]],T_crits[3:],1)
def linear_model(x, m, c):
    return m * x + c

try:
    popt, pcov = curve_fit(
        linear_model,
        fit_data,
        T_crits,
        sigma=L_errors,       # weights from errors
        absolute_sigma=True   # ensures errors are treated as absolute
    )
except RuntimeError as e:
    print(f"Fit failed: {e}")
    exit(1)

# Extract fit parameters and their uncertainties
m_fit, c_fit = popt
m_err, c_err = np.sqrt(np.diag(pcov))

print(f"Slope (m) = {m_fit:.4f} ± {m_err:.4f}")
print(f"Intercept (c) = {c_fit:.4f} ± {c_err:.4f}")
ax_crit.set_xlabel(r'$\frac{1}{L}$')
ax_crit.set_ylabel(r'$T_c(L)$')
# print(coef)
print(fit_data)
x = np.linspace(min(fit_data),max(fit_data),2)
ax_crit.plot(x,m_fit*x+c_fit,label="Linear fit, " + r'$T_c(\infty)=' + "{:.3f}".format(c_fit) + r'\pm' + "{:.3f}".format(c_err) + r'$')
ax_crit.set_title("mc={}, meas={}".format(mc,meas))
plt.grid()
plt.legend()
plt.show()
