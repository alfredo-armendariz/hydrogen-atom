## Compilador y banderas
#FC = gfortran
#FLAGS = -Wall -Wextra -pedantic -fopenmp
#LIBS = -llapack -lblas
#EXEC = parhamiltonian
#
## Regla para compilar archivos .f90 a .0
#%.o: %.f90
#	$(FC) $(FLAGS) -c $<
#
## Enlazar objetos		 
#$(EXEC): vectores.o polynomials.o physical_constants.o quadrature.o parhamiltonian.o
#	$(FC) $(FLAGS) $(LIBS) -o $(EXEC) vectores.o polynomials.o physical_constants.o quadrature.o parhamiltonian.o
#
## Limpiar
#clean:
#	rm -f *.o *.mod $(EXEC) 

# Compilador y banderas
FC = gfortran
FLAGS = -Wall -Wextra -pedantic -fopenmp
DEBUG_FLAGS = -g -fcheck=all -fbacktrace -ffpe-trap=zero,invalid,overflow,underflow
OPT_FLAGS = -O2
SELECTED_FLAGS = $(DEBUG_FLAGS) $(FLAGS)  # Cambia a $(OPT_FLAGS) $(FLAGS) para versión optimizada
OPENBLAS_PATH = /opt/OpenBLAS
LIBS = -L$(OPENBLAS_PATH)/lib -lopenblas -lpthread -llapack -lblas
INCLUDES = -I$(OPENBLAS_PATH)/include 
#LIBS = -lopenblas #-llapack -lblas
EXEC = parhamiltonian

# Regla para compilar archivos .f90 a .0
%.o: %.f90
	$(FC) $(FLAGS) -c $<

# Enlazar objetos		 
$(EXEC): vectores.o polynomials.o physical_constants.o quadrature.o parhamiltonian.o
	$(FC) $(FLAGS) $(LIBS) -o $(EXEC) vectores.o polynomials.o physical_constants.o quadrature.o parhamiltonian.o

# Limpiar
clean:
	rm -f *.o *.mod $(EXEC) 
