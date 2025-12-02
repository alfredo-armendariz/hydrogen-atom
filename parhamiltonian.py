import scipy.integrate as spi
import scipy.special as sp
import numpy as np
import matplotlib.pyplot as plt
from scipy.constants import e, m_e, hbar, pi, h
from scipy.constants import physical_constants
from multiprocessing import Pool, cpu_count

# Definir parámetros
n_max = 300
a0 = physical_constants["Bohr radius"][0]
a = 40*a0#100 * a0
l = 0

# Función a integrar

def l_1(n):
    # Aproximación cerca de x = 0
    #threshold = 1e-10
    #integral1, _ = spi.quad(lambda x: (n**2 * x) / 2, 0, threshold)
    integral2, _ = spi.quad(lambda x: (1 - np.cos(n * pi * x)) / x, 0, 1)
    return integral2#1 + integral2
def l_2(n):
    # Aproximación cerca de x = 0
    #threshold = 1e-6
    #integral1, _ = spi.quad(lambda x: (n**2 ) / 2, 0, threshold)
    integral2, _ = spi.quad(lambda x: (1 - np.cos(n * pi * x)) / x, 0, 1)
    return integral2#1 + integral2


#def l_1(n):
#    integral, error = spi.quad(lambda x: ((n*pi)**2 * x)/2 - ((n*pi)**2 * x)** 2 / 24, 0, 1)
#    #integral, error = spi.quad(lambda x: (1 - np.cos(n * x)) / x, 0, 1)
#    return integral
#def l_2(n):
#    integral, error = spi.quad(lambda x: ((n*pi)**2)/2 - ((n*pi)**4 * x) / 24, 0, 1)
#    #integral, error = spi.quad(lambda x: (1 - np.cos(n * x)) / x**2, 0, 1)
#    return integral
    
# Función para calcular un elemento de la matriz Hamiltoniana
def calculate_hamiltonian_element(args):
    n, m, a, a0, l = args
    ham_element = - 2 * (a0 / a) * ( l_1(n+m) - l_1(n-m) ) + l*(l+1) * (a0 / a)**2 * ( l_2(n+m) - l_2(n-m) )

    if n == m:
        ham_element += (pi * n * a0 / a)**2
    return n, m, ham_element

# Inicializar la matriz Hamiltoniana
ham = np.zeros((n_max, n_max))

# Preparar los argumentos para la paralelización
args_list = [(n, m, a, a0, l) for n in range(n_max) for m in range(n_max)]

# Paralelización con multiprocessing
if __name__ == "__main__":
    # Usar todos los núcleos disponibles
    with Pool(cpu_count()) as pool:
        results = pool.map(calculate_hamiltonian_element, args_list)

    # Llenar la matriz Hamiltoniana con los resultados
    for n, m, ham_element in results:
        ham[n, m] = ham_element

    # Comprobar el primer valor
    print( ham[1,1], ham[2,2], pi)
    # Diagonalizar la matriz Hamiltoniana
    eigenvalues, eigenvectors = np.linalg.eigh(ham)

    # Ordenar los valores propios y los vectores propios
    sorted_indices = np.argsort(eigenvalues)
    eigenvalues = eigenvalues[sorted_indices]
    eigenvectors = eigenvectors[:, sorted_indices]

    # Imprimir los valores propios
    print("Valores propios ordenados:", eigenvalues)

    # Función para obtener las funciones propias
    #def eigenfunction(r, n, eigenvectors, beta_nl, l, a):
    #    eigenfunction_value = 0
    #    for i in range(n_max):
    #        eigenfunction_value += eigenvectors[i, n] * sp.jv(l, beta_nl[i] * r / a)
    #    return eigenfunction_value

    def eigenfunction(r, n, eigenvectors, a):
        eigenfunction_value = 0
        for i in range(n_max):
            #eigenfunction_value += eigenvectors[i, n] * np.sqrt(2/a) * np.sin( i * pi * r / a) / r
            eigenfunction_value += eigenvectors[i, n] * np.sqrt(2/a) * np.sin( i * pi * r / a)  / r
            #eigenfunction_value += eigenvectors[i, n] * np.sin( i * pi * r/a) * a / r
            #eigenfunction_value += eigenvectors[i, n] * np.sqrt(2) * np.sin( i * pi * r )
        return eigenfunction_value
    
    # Ejemplo de cómo obtener la función propia para el primer valor propio
    r_values = np.linspace(0, a/4, 1000)
    first_eigenfunction = [eigenfunction(r, 0, eigenvectors, a) for r in r_values]
    second_eigenfunction = [eigenfunction(r, 1, eigenvectors, a) for r in r_values]
    #third_eigenfunction = [eigenfunction(r, 2, eigenvectors, a) for r in r_values]
    #first_eigenfunction = [eigenfunction(r, 1, eigenvectors, a) for r in r_values]

    # Graficar la función propia
    plt.plot(r_values, first_eigenfunction)
    plt.plot(r_values, second_eigenfunction)
    #plt.plot(r_values, third_eigenfunction)
    plt.xlabel('r')
    plt.ylabel('Ψ(r)')
    plt.title('Función propia para el primer valor propio')
    plt.show()
