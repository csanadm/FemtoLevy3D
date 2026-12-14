import numpy as np
import matplotlib.pyplot as plt

# Load slices written by coulcorrfit3D.exe: axis, q, C_data, error, C_fit
data = np.loadtxt("coulcorrfit3D.out", comments="#")

fig, axs = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
labels = [r'$q_{\mathrm{out}}$ [GeV/$c$]', r'$q_{\mathrm{side}}$ [GeV/$c$]', r'$q_{\mathrm{long}}$ [GeV/$c$]']

for axis in range(3):
    sel = data[:, 0] == axis
    q, C, err, Cfit = data[sel, 1], data[sel, 2], data[sel, 3], data[sel, 4]
    axs[axis].errorbar(q, C, yerr=err, fmt='o', color='black', markersize=4, label='synthetic data')
    axs[axis].plot(q, Cfit, '-', color='red', label='fit')
    axs[axis].set_xlabel(labels[axis], fontsize=14)
    axs[axis].text(0.95, 0.95, 'other two $q$ in the lowest bin', transform=axs[axis].transAxes, ha='right', va='top', fontsize=10)

axs[0].set_ylabel(r'$C(q)$', fontsize=14)
axs[0].legend(loc='lower left', fontsize=11)
plt.tight_layout()
plt.savefig("coulcorrfit3D.png")
plt.savefig("coulcorrfit3D.pdf")
