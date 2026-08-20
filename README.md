# Ising-Model
This repository is meant to showcase some codes I wrote to simulate the Ising Model as part of the cource of Cooperative and Critical Phenomena, taken at the University of the Balearic Islands during the first semester of A.Y. 2025/26.
## Code structure
The _Metropolis algorithm_ was implemented on a square lattice of size $N=L\times L$ with periodic boundary conditions, for a system governed by the energy:

$$ E(\textbraceleft s_i \textbraceright)=\frac{J}{2} \sum_{\langle ij\rangle} s_is_j $$

setting the parameter $J=1$ and the Boltzmann constant $k_B=1$, so that all temperatures are measured in units of $J/k_B$. 
Before starting the measurements, for every sampled value of the temperature a fixed amount of Monte Carlo thermalization steps are performed. 
The measurement procedure for an interval of temperatures $[T_{\text{bottom}},T_{\text{top}}]$ is, starting from $T=T_{\text{top}}$:
- perform some Monte Carlo steps for thermalization (default at 1000).
- between each measure perform a number ${\textbf{mc}}$ Monte Carlo steps.
- perform a number ${\textbf{meas}}$ of measures to compute averages and errors. 
\end{itemize}
Then the final spin configuration of the lattice is used as a starting point before thermalizing for the next temperature $T=T_{\text{top}}-\Delta T$. All is repeated until the lowest measuring temperature $T=T_{\text{bottom}}$ is reached.
