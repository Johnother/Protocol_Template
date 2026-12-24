import numpy as np
import scipy.constants as const
import matplotlib.pyplot as plt
from uncertainties import ufloat, umath, unumpy as unp
from scipy.optimize import curve_fit
import pandas as pd

def cos_fit(x, A, B):
    return A * np.cos(np.deg2rad(x - B))**2 


#pair source
print("Pair source:")

pair_data = pd.read_csv("data/4.1.csv", sep=";", header=None, decimal=",")

T, A, TA = pair_data.iloc[[10, 11, 13], 1].astype(float).values

del_t = 5e-9

g_ps = TA/(T*A*del_t)

print(f"g_ps^2 (0) = {g_ps}")



#Hanbury Brown-Twiss
print("\n Hanbury Brown-Twiss:")

g_hbt = []

for i in range(1,11):
    hbt_data = pd.read_csv(f"data/hbt_{i}.csv", sep=";", header=None, decimal=",")

    g = hbt_data.iloc[0, 1]
    g_hbt.append(g)

g_hbt_mean = np.mean(g_hbt)
g_hbt_std_mean = np.std(g_hbt, ddof=1) / np.sqrt(len(g_hbt))


print(f"g_hbt^2(0) ={g_hbt_mean} ± {g_hbt_std_mean}")




#maluses law
print("\n Maluses law:")

malus_data = pd.read_csv("data/malus.csv", sep=";", decimal=",", usecols=[0, 1, 2])


angle = malus_data.iloc[:, 0].to_numpy()
coincidence_rate = malus_data.iloc[:, 1].to_numpy()
g2 = malus_data.iloc[:, 2].to_numpy()



popt, pcov = curve_fit(cos_fit,angle,coincidence_rate,p0=[max(coincidence_rate)-min(coincidence_rate), 0])
perr = np.sqrt(np.diag(pcov))
a = ufloat(popt[0], perr[0])
b = ufloat(popt[1], perr[1])


fig, ax = plt.subplots(layout="constrained")
ax.scatter(angle,coincidence_rate,marker="x",color="darkorange",label="coincidence rate")

x_lin = np.linspace(min(angle),max(angle),500)
ax.plot(x_lin, cos_fit(x_lin, *popt),color="darkorchid", label="cosine fit")

ax.set_xlabel(r"$\varphi$ [\textdegree]")
ax.set_ylabel(r"Coincidence rate [Hz]")


ax.grid()
ax.legend()

fig.savefig("images/malus.pdf")

print("fit parameters:")
print(f"a = {a}")
print(f"b = {a}")