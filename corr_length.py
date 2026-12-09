import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

#DESCRIPTION: this code reads the data about the correlation length and computes the critical exponent

r = []
g = []
g_new = []
xi = []
T_to_plot = []

xi_sigma = []
log_mode = False
L= 64
mc=50
meas = 100
upper_limit_fit = 2.3
lower_limit_fit = 2.15

#Here we open the file following the naming convention of the C++ code that produced the data
with open("scaling_xi_L/bis{}_{}_testcorr_func_{}_critical.txt".format(mc,meas,L),"r") as f:
    for line in f:
        T = float(line.split()[0])
        if (T>lower_limit_fit and T<upper_limit_fit):
            T_to_plot.append(T)
            g = [float(el) for el in line.split()[1:32]]
            g_new = []
            for i in range(0,len(g)):
                if(g[i]>0):
                    g_new.append(g[i])
                else:
                    break
            r = range(0,len(g_new))

            #Each line in the files corresponds to the correlation funciton computed for a differnt value of the temperature
            #That data is fit to an exponential model to extrac the correlation length
            def exp_model(x, a):
                return np.exp(-x/a)

            try:
                popt, pcov = curve_fit(
                    exp_model,
                    np.array(r),
                    np.array(g_new),
                )
            except RuntimeError as e:
                print(f"Fit failed: {e}")
                exit(1)

            #Fit parameters and uncertainties
            xi_fit,= popt
            xi_err,= np.sqrt(np.diag(pcov))

            # print(f"Slope(m)={xi_fit:.4f}±{xi_err:.4f}")
            xi.append(xi_fit)
            xi_sigma.append(xi_err)

max_xi = max(xi)
max_xi_index = xi.index(max_xi)
print("max correlation: {}, error{}, at: T={}".format(max_xi,xi_sigma[max_xi_index],T_to_plot[max_xi_index]))

fig,ax = plt.subplots()

ax.scatter(T_to_plot,xi,marker='o',s=10,edgecolor='black')
ax.errorbar(T_to_plot,xi,yerr=xi_sigma,ls='none')
plt.grid()
ax.set_title("m={}, mc={}, L={}".format(mc,meas,L))
ax.set_xlabel(r'$T$')
ax.set_ylabel(r'$\xi$')
plt.show()

#Here we perform a linear fit for the data if the correlation length as a function of the temperature
def linear_model(x, ang_coef, c):
    return ang_coef * x + c

T_bar = []
Tc=upper_limit_fit
xi_barr = []
left_lim = 20
right_lim = 1
# error = [abs(1.0/xi[i])*xi_sigma[i] for i in range(0,len(xi_sigma[lim:]))]
error = []

for i in range(0,len(T_to_plot)):
    t = (T_to_plot[i]-Tc)/Tc
    if(t<0):
        T_bar.append(np.log(-t))
        xi_barr.append(np.log(xi[i]))
        error.append(abs(1.0/xi[i])*xi_sigma[i])

try:
    popt, pcov = curve_fit(
        linear_model,
        T_bar[left_lim:-right_lim],
        xi_barr[left_lim:-right_lim],
        sigma=error[left_lim:-right_lim],
        absolute_sigma=True
    )
except RuntimeError as e:
    print(f"Fit failed: {e}")
    exit(1)

m_fit,c_fit= popt
m_err,c_err= np.sqrt(np.diag(pcov))

print(f"Slope(m)={m_fit:.4f}±{m_err:.4f}")
print(f"Intercept(c)={c_fit:.4f}±{c_err:.4f}")

fig3,ax3 = plt.subplots()
theoretical_slope = -1
x=np.linspace(min(T_bar),max(T_bar),2)
ax3.scatter(T_bar,xi_barr,marker='o',s=10,edgecolor='black')
ax3.errorbar(T_bar,xi_barr,yerr=error,ls='none')
ax3.plot(x,m_fit*x+c_fit,label="linear fit, " + r'$\nu=' + "{:.2f}".format(-m_fit) + r'\pm'+ "{:.2f}".format(m_err) + r'$')
ax3.plot(x,theoretical_slope*(x-x[-1])+xi_barr[-1],label="Theory, " + r'$\nu=' + "{}".format(-theoretical_slope) + r'$')
ax3.set_xlabel(r'$\log(-t)$')
ax3.set_ylabel(r'$\log(\xi)$')
ax3.set_title("L={}, mc={}, meas={}".format(L,mc,meas))

print("t-test: {}".format((theoretical_slope-m_fit)/m_err))
print("relative error: {}".format((theoretical_slope-m_fit)/theoretical_slope))
plt.grid()
plt.legend()
plt.show()
