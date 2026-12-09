# Ising-Model
This repository is meant to showcase some codes I wrote to simulate the Ising Model as part of the course of Cooperative and Critical Phenomena, taken at the **University of the Balearic Islands** during the first semester of A.Y. 2025/26.
## Code structure: Metropolis algorithm
The _Metropolis algorithm_ was implemented on a square lattice of size $N=L\times L$ with periodic boundary conditions, for a system governed by the energy:

$$ E(\textbraceleft s_i \textbraceright)=\frac{J}{2} \sum_{\langle ij\rangle} s_is_j $$

setting the parameter $J=1$ and the Boltzmann constant $k_B=1$, so that all temperatures are measured in units of $J/k_B$. 
The measurements are performed through program obtained by compiling _meas_optimized.cpp_, for every sampled value of the temperature a fixed amount of Monte Carlo thermalization steps are performed. 
The measurement procedure for an interval of temperatures $[T_{\text{bottom}},T_{\text{top}}]$ is, starting from $T=T_{\text{top}}$:
- perform some Monte Carlo steps for thermalization (default at 1000).
- between each measure perform a number ${\textbf{mc}}$ Monte Carlo steps.
- perform a number ${\textbf{meas}}$ of measures to compute averages and errors. 
\end{itemize}
Then the final spin configuration of the lattice is used as a starting point before thermalizing for the next temperature $T=T_{\text{top}}-\Delta T$. All is repeated until the lowest measuring temperature $T=T_{\text{bottom}}$ is reached.

## Results
One of the thing we can evaluate is the correlation time $t_c$, computed by analyzing the behavior of the correlation function 

$$ \chi(t)=\int dt'[M(t+t')M(t') -\big\langle M \big\rangle^2] $$

where $M(t')$ indicates the magnetization value at a given time in terms of Monte Carlo steps. An exponential decay $\chi(t)\simeq e^{-\frac{t}{t_c}}$ is expected, regulated by the magnitude of $t_c$. The values of $\chi(t)$ at different times are calculated by the program obtained from _autocorr.cpp_. For instance here I report the study for three different temperatures, along with a fit to obtain $t_c$, done with the script _plot_data.py_
<p align="center">
<img src="results/autocorr_time_T3_32.png" alt="Alt Text" width="250" height="250">
<img src="results/autocorr_time_T2.5_32.png" alt="Alt Text" width="250" height="250">
<img src="results/autocorr_time_T2.6_32.png" alt="Alt Text" width="250" height="250">
</p>
The calculation at T=3 was chosen as a reference to set at least mc=20 for all future analyses. (This is not the most precise thing, as autocorrelation should enter in the computatio of the error) The evidence of the critical slowing down can be seen as $T=T_c$ is approached.

The code from _meas_corrected.cpp_ computes the quantities:
- $m=\frac{1}{N}\big<M\big>=\frac{1}{N}\sum_{i=1}^N s_i$
- $u=\frac{\big<H\big>}{N}$
- $c_v=\frac{1}{NT^2}(\big<H^2\big>-\big<H\big>^2)=\frac{1}{NT^2}\hat{\sigma}^2[H]$
- $\chi=\frac{N}{T}(\big<m^2\big>-\big<m\big>^2)=\frac{1}{T}\hat{\sigma}^2[M]$

For instance, by analyzing the region $T\in[0,5]$ and taking measures every $\Delta T=0.1$, besides for the region $T\in[T_c-0.25,T_c+0.25]$ where $\Delta T=0.05$ was chosen, the following behaviors for the thermodynamic quantities where obtained (for different lattice sizes):
We report the results:

<p align = "center">
<img src="results/basic_m_20_300.png" width="250" height="250">
<img src="results/basic_u_20_300.png" width="250" height="250">
  </p>
  
<p align = "center">
<img src="results/basic_c_20_300.png" width="250" height="250">
<img src="results/basic_chi_20_300.png" width="250" height="250">
</p>

Plots have been performed using the script _plot_meas.py_. Always using this script, the critical temperature has been computed. At a given lattice size $L$, the critical temperature was taken as the one at which the magnetic susceptibility $\chi$ has a maximum, since it is one of the two diverging quantitites near $T_c$. This way we have some data for the critical temperature as a function of the lattice size $T_c(L)$. Since the true value should be achieved in the limit $L\to\infty$, we plotted $T_c$ as a function of $\frac{1}{L}$ and performed a linear fit, so that we could extrapolate the value with abscissa $\frac{1}{L}=0$ as the value corresponding to the continuum limit.

<p align="center">
<img src="results/Critical_Temp_20_300.png" alt="Alt Text" width="350" height="350">
</p>

The different thermodynamic quantities should follow a relation $(-t)^E$, where $t=\frac{T-T_c}{T_c}$ and $E$ is the given critical exponent. By plotting the data in a log-log scale and performing linear fit we can extract the values for the exponents for the quantities of interest in this analysis. This graphs have been produced with the code _crit_region_v2.py_ using the data from the file _50_100_testdata_80_critical.txt_ for all except for the correlation length $\xi$. To compute this last quantity instead, we used the code _corr_length.py_ with the data _scaling_xi_L/bis50_100_testcorr_func_64_critical.txt_. This data comes from the script _meas_optimized.cpp_, which computes the correlation function for different values of the temperature

$$ g(r)=\langle(s_i-m)(s_j-m)\rangle $$

where $s_i,s_j$ are the spins at the i-th and j-th sites of the lattice and $r=\sqrt{(x_i-x_j)^2 + (y_i-y_j)^2}$ is the distance between them.
The python code, instead, fits the data for a given temperature to an exponential model, as the correlation function should behave like $g(r)\simeq e^{-\frac{r}{\xi}}$. After doing so, we have the data for the correlation length $\xi$ as a function of temperature and we arre able to perform a linear fit in log-log scale as we did for the other quantities.

<p align = "center">
<img src="results/m_crit_50_100_80.png" width="250" height="250">
<img src="results/nu_50_100_64.png" width="250" height="250">
</p>

<p align = "center">
<img src="results/c_crit_50_100_80.png" width="250" height="250">
<img src="results/chi_crit_50_100_80.png" width="250" height="250">
</p>

The correlation length depends on the temperature, as its maximum should be proportional to the lattice size $\max(\xi)\propto L$. A similar thing happens for the susceptibility, as there should be a relation $\max(\chi)\propto L^{\frac{\gamma}{\nu}}$. Both this properties were verified

<p align = "center">
<img src="results/Corr_length_50_100.png" width="250" height="250">
<img src="results/scaling_xi_L.png" width="250" height="250">
</p>
<p align = "center">
<img src="results/scaling_chi_L.png" width="350" height="350">
</p>

At last, statistical mechanics tells us that there should be a universal scaling function for the quantity $\chi L^{-\frac{\gamma}{\nu}}$ as a function  of $tL^{\frac{1}{\nu}}$. This means that if we plot these quantities for different values of $L$ they should all fall on the same curve.

<p align = "center">
<img src="results/Univ_scaling_20_300.png" width="350" height="350">
</p>
