import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.pyplot import figure
from matplotlib import rc

#rc('font', **{'family':'serif','serif':['Palatino']})
#rc('text', usetex=True)

#figure(figsize=(9, 7.5), dpi=200)
figure(figsize=(12, 9), dpi=200)

#data_2l_1p58e19 = pd.read_csv('output/signal_npot1p58e19.csv',header=None)
#data_2l_1p58e19 = pd.read_csv('output/csv_jpsi1p7e-6/signal_npot1p58e19.csv',header=None)
#data_2l_5e21 = pd.read_csv('output/signal_npot5e21.csv',header=None)
data_2l_5e21 = pd.read_csv('output/signal_ix0_iy0_npot5e21.csv',header=None)
#data_2l_5e21 = pd.read_csv('output/csv_jpsi1p7e-6/signal_npot5e21.csv',header=None)
fermini = pd.read_csv('others/fermini.csv',header=None)
miniboone = pd.read_csv('others/miniboone.csv',header=None)
lsnd = pd.read_csv('others/lsnd.csv',header=None)
slac = pd.read_csv('others/slac.csv',header=None)
colliders = pd.read_csv('others/colliders.csv',header=None)
milliqan = pd.read_csv('others/milliqan.csv',header=None)
argoneut = pd.read_csv('others/argoneut_sort.csv',header=None)
bebc = pd.read_csv('others/bebc.csv',header=None)
charmii = pd.read_csv('others/charmii.csv',header=None)
na64 = pd.read_csv('others/NA64mu_5e13EOT_epsilon_vs_mchi_GeV.txt',header=None)
formosa = pd.read_csv('others/FORMOSA.csv',header=None)
mq_run3 = pd.read_csv('others/mq_run3.csv',header=None)
sensei = pd.read_csv('others/sensei.csv',header=None)

x = np.arange(0.01, 2.01, 2.0/501)
y = np.geomspace(10**(-5), 1, num=501)

plt.contour(x, y, data_2l_5e21, [77], colors = 'red', linewidths=2) #77 is when bkg is 1500 (CLs)
plt.plot(10, 5, color = 'red', label='SUBMET expected ($\mathrm{N}_\mathrm{POT} =  5 \\times 10^{21}$)', ls='-')  #label='SUBMET (DCR=500 Hz,  $\mathrm{N}_\mathrm{POT} =  5 \\times    10^{21}$)', ls='-')

#plt.contour(x, y, data_2l_1p58e19, [7], colors = 'blue', linestyles = 'dashed', linewidths=2) #s=7 is for b=7
#plt.contour(x, y, data_2l_1p58e19, [5], colors = 'blue', linestyles = 'dashed', linewidths=2) #s=5 is for b=3
plt.plot(10, 5, color = 'blue', label='SUBMET expected ($\mathrm{N}_\mathrm{POT} =  1.6 \\times 10^{19}$)', ls='--')  #label='SUBMET (DCR=500 Hz,  $\mathrm{N}_\mathrm{POT} =  5 \\times    10^{21}$)', ls='-')


plt.fill_between(slac[0], slac[1], 2, label = 'SLAC', alpha=0.5, color = 'gold') #'orange')
plt.fill_between(sensei[0], sensei[1], 2, label = 'SENSEI@MINOS', alpha=0.5, color = 'orange')
plt.fill_between(mq_run3[0], mq_run3[1], 2, label = 'MilliQan Run3', alpha=0.5, color = 'lightcoral')
plt.fill_between(bebc[0], bebc[1], 2, label = 'BEBC', alpha=0.5, color = 'gray')
plt.fill_between(argoneut[0], argoneut[1], 2, label = 'ArgoNeuT', alpha=0.5, color = 'mediumorchid')
plt.fill_between(miniboone[0], miniboone[1], 2, label = 'MiniBooNE', alpha=0.5, color = 'cornflowerblue') #'purple')




plt.xscale('log')
plt.yscale('log')
plt.xlabel('$m_{\chi}$ [$\mathrm{GeV}/\mathrm{c}^2$]',fontsize=20)
plt.ylabel('$\epsilon=Q/e$',fontsize=20)
plt.xticks(fontsize=20)
plt.yticks(fontsize=20)
plt.xlim(0.01, 10)
plt.ylim(0.00001*8, 0.02)
plt.legend(ncol=2)
plt.legend(loc=4,fontsize = 'large')
plt.savefig('sensitivity_qe_30_npot2e18.pdf')
#plt.show()





