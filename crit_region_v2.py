import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

#DESCRIPTION: This code is used to calculate the critical exponents of some important thermodynamical quantities.
#Here we choose the parameters corresponding to the simulations we want to analyze
L=80
mc = 50
meas = 100

T = []
m = []
dm = []
u = []
du = []
c = []
dc = []
chi = []
d_chi = []
N=L**2

#Here we open the file following the naming convention of the C++ code that produced the data
with open("{}_{}_testdata_{}_critical.txt".format(mc,meas,L)) as f:
    for line in f:
        #deviation from the true value of ΔT = T - T_c
        tmtc=float(line.split()[0])-2.269
        #for a given range of values of the deviation ΔT we read the thermodynamic quantities to analyze the relation
        # as a function of (-t)^exponent so that we can extract the value of the critical exponent
        if(-0.25<tmtc and tmtc<0):
            T.append(-tmtc/2.269)
            m.append(float(line.split()[1]))
            dm.append(float(line.split()[2]))
            u.append(float(line.split()[3])/N)
            du.append(float(line.split()[4])/N)
            c.append(float(line.split()[5])/N)
            dc.append(float(line.split()[6])*2.0/N)
            chi.append(float(line.split()[7]))
            d_chi.append(float(line.split()[8])*2.0)

#here we choose the particular thermodynamic quantity that we want to compute. In this case we are looking at the susceptibility
therm_var = chi
d_therm_var = d_chi
ylabel = r'$\log(\chi)$'
print(therm_var)
print(d_therm_var)

fig,ax = plt.subplots()
ax.set_xlabel(r'$\log(-t)$')
ax.set_ylabel(ylabel)
ax.set_title("L={}, mc={}, meas={}".format(L,mc,meas))

limit_fit = 4
limit_plot = 1
log_mode = True
#true value to use as a comaprison
theoretical_slope = -1.75
if(log_mode):
    #everythin is plotted in logscale, so that we can extract the exponent with a simple linear fit
    therm_var_bar = np.log(therm_var[limit_plot:])
    d_therm_var_bar = [abs(1.0/therm_var[i])*d_therm_var[i] for i in range(0,len(therm_var[limit_plot:]))]
    T_bar = np.log(T[limit_plot:])
    x=np.linspace(min(T_bar),max(T_bar),2)
    ax.scatter(T_bar,therm_var_bar,marker='o',s=10,label="L={}".format(L),edgecolor='black')
    ax.errorbar(T_bar,therm_var_bar,yerr=d_therm_var_bar,ls='none')

    therm_var_bar = np.log(therm_var[limit_fit:])
    d_therm_var_bar = [abs(1.0/therm_var[i])*d_therm_var[i] for i in range(0,len(therm_var[limit_fit:]))]
    T_bar = np.log(T[limit_fit:])
    def linear_model(x, ang_coef, c):
        return ang_coef * x + c

    try:
        popt, pcov = curve_fit(
            linear_model,
            T_bar,
            therm_var_bar,
            sigma=d_therm_var_bar,
            absolute_sigma=True
        )
    except RuntimeError as e:
        print(f"Fit failed: {e}")
        exit(1)

    #Extract fit parameters and their uncertainties
    m_fit,c_fit = popt
    m_err,c_err = np.sqrt(np.diag(pcov))

    print(f"Slope(m)={m_fit:.4f}±{m_err:.4f}")
    print(f"Intercept(c)={c_fit:.4f}±{c_err:.4f}")
    ax.plot(x,m_fit*x+c_fit,label="linear fit, " + r'$\gamma=' + "{:.3f}".format(-m_fit) + r'\pm' + "{:.3f}".format(m_err) +r'$')
    ax.plot(x,theoretical_slope*(x-x[-1])+therm_var_bar[-1],label="theory, " + r'$\gamma=' + "{}".format(-theoretical_slope) + r'$')
    print("t-test: {}".format((theoretical_slope-m_fit)/m_err))
    print("relative error: {}".format((theoretical_slope-m_fit)/theoretical_slope))
else:
    ax.scatter(T[limit_fit:],m[limit_fit:],marker='o',s=10,label="L={}".format(L),edgecolor='black')
    ax.errorbar(T[limit_fit:],m[limit_fit:],yerr=dm,ls='none')

plt.legend()
plt.grid()
plt.show()