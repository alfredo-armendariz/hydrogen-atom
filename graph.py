import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt('wavefunctions.dat', skiprows=1)
r = data[:,0]
#psi1, psi2, psi3 = data[:,1], data[:,2], data[:,3]
psi1 = data[:,1]
psi2 = data[:,2]
psi3 = data[:,3]

plt.figure(figsize=(10,6))
plt.plot(r, psi1, label='Estado fundamental')
plt.plot(r, psi2, label='Primer estado excitado')
plt.plot(r, psi3, label='Primer estado analitico')
#plt.plot(r, psi3, label='Segundo estado excitado')
plt.xlabel('r (m)')
plt.ylabel('ψ(r)')
plt.title('Funciones de onda del par de hidrógeno')
plt.legend()
plt.grid(True)
plt.show()
