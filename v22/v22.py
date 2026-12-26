import numpy as np
import scipy.constants as const
import matplotlib.pyplot as plt
from uncertainties import ufloat, umath, unumpy as unp
from scipy.optimize import curve_fit
import pandas as pd

def cos_fit(x, A, B):
    return A * np.cos(np.deg2rad(x - B))**2 

def abw(exp, theo):
    return np.abs((exp-theo)/theo)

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

#print(g_hbt)

g_hbt_mean = np.mean(g_hbt)
g_hbt_std_mean = np.std(g_hbt, ddof=1) / np.sqrt(len(g_hbt))


print(f"g_hbt^2(0) ={g_hbt_mean} ± {g_hbt_std_mean}")

g_abw = abw(g_hbt_mean,1)
print(f"delta g_hbt^2(0) = {g_abw}")



#Grangier-Roger-Aspect
print("\n Grangier-Roger-Aspect:")

g_gra1 = []

for i in range(1,11):
    gra1_data = pd.read_csv(f"data/gra1_{i}.csv", sep=";", header=None, decimal=",")

    g = gra1_data.iloc[2, 1]
    g_gra1.append(g)

print("Measurement time: 1s")
#print(g_gra1)

g_gra1_mean = np.mean(g_gra1)
g_gra1_std_mean = np.std(g_gra1, ddof=1) / np.sqrt(len(g_gra1))


print(f"g_gra^2(0) ={g_gra1_mean} ± {g_gra1_std_mean}")



g_gra2 = []

for i in range(1,11):
    gra2_data = pd.read_csv(f"data/gra2_{i}.csv", sep=";", header=None, decimal=",")

    g = gra2_data.iloc[2, 1]
    g_gra2.append(g)

print("Measurement time: 20s")
#print(g_gra2)

g_gra2_mean = np.mean(g_gra2)
g_gra2_std_mean = np.std(g_gra2, ddof=1) / np.sqrt(len(g_gra2))


print(f"g_gra^2(0) ={g_gra2_mean} ± {g_gra2_std_mean}")




#maluses law
print("\n Maluses law:")

malus_data = pd.read_csv("data/malus.csv", sep=";", decimal=",", usecols=[0, 1, 2])
malus_data = malus_data.sort_values(by=malus_data.columns[0])

angle = malus_data.iloc[:, 0].to_numpy()
coincidence_rate = malus_data.iloc[:, 1].to_numpy()
g2_malus = malus_data.iloc[:, 2].to_numpy()



popt, pcov = curve_fit(cos_fit,angle,coincidence_rate,p0=[max(coincidence_rate)-min(coincidence_rate), 0])
perr = np.sqrt(np.diag(pcov))
a = ufloat(popt[0], perr[0])
b = ufloat(popt[1], perr[1])


fig, ax = plt.subplots(layout="constrained")
ax.scatter(angle,coincidence_rate,marker="x",color="darkorange",label="Coincidence rate")

x_lin = np.linspace(min(angle),max(angle),500)
ax.plot(x_lin, cos_fit(x_lin, *popt),color="cornflowerblue", label="cosine fit")

ax.set_xlabel(r"$\varphi$ [$^\circ$]")
ax.set_ylabel(r"$R_{\mathrm{TB}}$ [Hz]")


ax.grid()
ax.legend()

fig.savefig("images/malus.pdf")

print("fit parameters:")
print(f"a = {a}")
print(f"b = {b}")

fig, ax = plt.subplots(layout="constrained")
ax.plot(angle,g2_malus,marker="x",color="darkorchid",label="Correlation function")


ax.set_xlabel(r"$\varphi$ [$^\circ$]")
ax.set_ylabel(r"$g_{\mathrm{GRA}}^2(0)$ [1]")


ax.grid()
ax.legend()

fig.savefig("images/malus_g.pdf")






#Grangier-Roger-Aspect wiht classical light
print("\n Grangier-Roger-Aspect with classical light:")

g_class = []

for i in range(1,11):
    class_data = pd.read_csv(f"data/class_{i}.csv", sep=";", header=None, decimal=",")

    g = class_data.iloc[2, 1]
    g_class.append(g)

#print(g_class)

g_class_mean = np.mean(g_class)
g_class_std_mean = np.std(g_class, ddof=1) / np.sqrt(len(g_class))


print(f"g_gra^2(0) ={g_class_mean} ± {g_class_std_mean}")

g_abw = abw(g_class_mean,2)
print(f"delta g_gra^2(0) = {g_abw}")