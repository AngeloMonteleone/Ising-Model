import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

line1 = []
line2 = []

T=3
L=32

with open("other_data/chi_T{}_{}.txt".format(T,L),"r") as f:
    for line in f:
        val = float(line.split()[1])
        if(val>0):
            line1.append(float(line.split()[0]))
            line2.append(np.log(val))
        else:
            break

# with open("chi.txt","r") as f:
#     for line in f:
#         val = float(line.split()[1])
#         step = float(line.split()[0])
#         if(val>0 and  np.log(step)<2):
#             line1.append(np.log(step))
#             line2.append(np.log(val))
#         else:
#             break

fit_limit = 11
# coef = np.polyfit(line1[:fit_limit],line2[:fit_limit],1)
# print(coef)

fig,ax = plt.subplots()
ax.set_xlabel(r'$t$')
ax.set_ylabel(r'$\log(\chi(t))$')
plt.scatter(line1,line2,s=10,edgecolor='black', label = "autocorrelation")

# x=np.linspace(min(line1),max(line1),2)
# plt.plot(x,coef[0]*x+coef[1],label="linear fit " + r'$t_c=$' + "{:.3f}".format(-1/coef[0]))
# plt.legend()
# plt.title("T={}, L={}".format(T,L))
# plt.grid()
# plt.show()

def linear_model(x, ang_coef, c):
        return ang_coef * x + c

try:
    popt, pcov = curve_fit(
        linear_model,
        line1[:fit_limit],
        line2[:fit_limit],
        absolute_sigma=True
    )
except RuntimeError as e:
    print(f"Fit failed: {e}")
    exit(1)

m_fit,c_fit= popt
m_err,c_err= np.sqrt(np.diag(pcov))

print(f"Slope (m) = {m_fit:.4f} ± {m_err:.4f}")
print(f"Intercept (c) = {c_fit:.4f} ± {c_err:.4f}")
print("t_c: {} ± {}".format(-1/m_fit,(1/m_fit**2)*m_err))

x=np.linspace(min(line1),max(line1),2)
plt.plot(x,m_fit*x+m_err,label="linear fit " + r'$t_c=' + "{:.1f} ± {:.1f}".format(-1/m_fit,(1/m_fit**2)*m_err) + r'$')
plt.legend()
plt.title("T={}, L={}".format(T,L))
plt.grid()
plt.show()