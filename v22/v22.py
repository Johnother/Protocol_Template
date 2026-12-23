import numpy as np
import scipy.constants as const
import matplotlib.pyplot as plt
from uncertainties import ufloat, umath, unumpy as unp
from scipy.optimize import curve_fit
import pandas as pd

def cos_fit(x, A, B):
    return A * np.cos(np.deg2rad(x - B))**2 

#maluses law

malus_data = pd.read_csv("data/malus.csv", sep=";", decimal=",", usecols=[0, 1, 2])


angle = malus_data.iloc[:, 0].to_numpy()
coincidence_rate = malus_data.iloc[:, 1].to_numpy()
g2 = malus_data.iloc[:, 2].to_numpy()



popt, pcov = curve_fit(cos_fit,angle,coincidence_rate,p0=[max(coincidence_rate)-min(coincidence_rate), 0])
perr = np.sqrt(np.diag(pcov))
A = ufloat(popt[0], perr[0])
B = ufloat(popt[1], perr[1])


fig, ax = plt.subplots(layout="constrained")
ax.scatter(angle,coincidence_rate,marker="x",color="darkorange",label="coincidence rate")
#ax.errorbar(unp.nominal_values(T2[~mask]),unp.nominal_values(I2[~mask]),yerr=unp.std_devs(I2[~mask]),fmt="x",color="grey",capsize=3,label="used for fit")

x_lin = np.linspace(min(angle),max(angle),500)
ax.plot(x_lin, cos_fit(x_lin, *popt),color="darkorchid", label="cosine fit")

ax.set_xlabel(r"$\varphi$ [\textdegree]")
ax.set_ylabel(r"Coincidence rate [Hz]")


ax.grid()
ax.legend()

fig.savefig("images/malus.pdf")

print("fit parameters:")
print(A)
print(B)