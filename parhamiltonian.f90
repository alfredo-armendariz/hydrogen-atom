program par_hydrogen
  use, intrinsic :: iso_fortran_env
  use polynomials
  use physical_constants
  use vectores
  use quadrature
  use omp_lib
  implicit none
  
  ! Index
  integer                 :: N, M                    ! N quadrature, M states
  integer                 :: i, j, k                 ! Contadores
  integer                 :: n_ = 100                 ! Contadores
  
  ! Hamiltonian
  real(8),    allocatable :: integral(:, :)          ! Integral matrix              Hnm(i,j)
  real(8),    allocatable :: eigenvalues(:)          ! Eigen values
  !real(8),    allocatable :: eigenvectors(:,:)    ! Eigenvectors

  ! Quadrature
  real(8),    allocatable :: x(:)                    ! Nodes
  real(8),    allocatable :: w(:)                    ! Weight
  real(8),    allocatable :: w_mapped(:)             ! Weight mapped
  real(8),    allocatable :: w__mapped(:)             ! Weight mapped
  real(8),    allocatable :: w___mapped(:)             ! Weight mapped
  real(8),    allocatable :: r_mapped(:)             ! Mesh radial (r*dr) r(i)
  real(8),    allocatable :: x_mapped(:)             ! Mesh radial (r*dr) r(i)
  real(8),    allocatable :: phi_mapped(:)             ! Mesh radial (r*dr) r(i)
  real(8),    allocatable :: theta_mapped(:)             ! Mesh radial (r*dr) r(i)

  ! Diagonalizar (CPU)
  ! dsyevd
  real(8),    allocatable :: work(:)                 ! Array de trabajo real
  integer,    allocatable :: iwork(:)                ! Array de trabajo entero
  integer                 :: lwork                   ! Tamaño optimo de work
  integer                 :: liwork                  ! Tamalo optimo de iwork
  integer                 :: info                    ! Variable de estado (0 = exito, >0 = error)
  ! zheevd
  !complex(8), allocatable :: work(:)                 ! Array de trabajo complejo
  !real(8),    allocatable :: rwork(:)                ! Array de trabajo real
  !integer,    allocatable :: iwork(:)                ! Array de trabajo entero
  !integer                 :: lwork, lrwork, liwork   ! Tamaños optimos
  !integer                 :: info                    ! Variable de estado

  !_________________________________________________________________________________________

  ! Physical
  ! Quantum numbers
  integer                 :: nl                      ! Principal quantum number
  integer                 :: l                       ! Angular momentum
  integer                 :: ml                      ! Angular momentum projection
  integer                 :: n_state                      ! Angular momentum projection
  ! Parameters
  real(8)                 :: a,a_adim                ! Box size
  ! Wavefunctions
  complex(8), allocatable :: psi(:,:,:)              ! Wavefunction numerical     
  real(8),    allocatable :: psi_r(:)                ! Wavefunction numerical     
  !real(8),    allocatable :: Rnl(:,:)                ! Radial function            
  complex(8), allocatable :: Ylm(:,:)                ! Spherical Harmonics
  ! Normalization
  real(8)                 :: norm                    ! Normalization wavefunction
  !real(8)                 :: A_r!,A_y                ! Normalization analytical
  ! Density probability
  real(8)                 :: prob                    ! Probability
  ! Coordinates
  real(8)                 :: x_, y_, z_              ! Cartesina coordinates
  !complex(8), parameter:: i_ =(0.0d0, 1.0d0)      ! Imaginary unit
  
  !_________________________________________________________________________________________

  ! Inicializar valores
  N       = 2000                ! Nodos for quadrature
  M       = 500                 ! Matrix size
  nl      = 3                   ! Quantum principal number
  l       = 2                   ! Angular momentum quantum number
  ml      = 0                   ! Projection angular momentum quantum number
  n_state = 1                   ! Projection angular momentum quantum number
  a       = 10*a0               ! Radio potential
  a_adim  = 10                  ! Radio adimensional

  !_________________________________________________________________________________________

  ! Asignar memoria para arreglos dinámicos
  ! Quadrature
  allocate(x(N), w(N))
  allocate(x_mapped(N))
  allocate(w_mapped(N))

  ! Hamiltonian
  allocate(integral(M, M))
  allocate(eigenvalues(M))

  ! Diagonalizar

  ! Wavefunction
  allocate(psi(n_,n_,n_))
  allocate(psi_r(n_))
  allocate(Ylm(n_,n_))
  !allocate(Rnl(N,5))
  
  !_________________________________________________________________________________________

  print*, "======================================================"
  print*, "Calculando dominio [0,1]"

  ! Quadrature

  ! Calcular 'N' nodos 'x' y pesos 'w' en el intervalo [0,1]
  call gauss_legendre_nodes_weights(N, x, w)
  
  !$OMP PARALLEL DO DEFAULT(NONE) &
  !$OMP SHARED(x, w, x_mapped, w_mapped, N) &
  !$OMP PRIVATE(i)
  do i = 1, N
     ! Intervalo [0,1]
     x_mapped(N - i + 1) = 0.5d0 * (1.0d0 + x(i))
     w_mapped(N - i + 1) = 0.5d0 * w(i)
  end do
  !$OMP END PARALLEL DO
  print*, "X Mapped", x_mapped(1), x_mapped(N)
  print*, "W Mapped", w_mapped(1), w_mapped(N)
  integral = 0.0d0

  !_________________________________________________________________________________________

  print*, "======================================================"
  print*, "Calculo de H:"

  ! Cálculo de la matriz de integrales (500x500)
  !$OMP PARALLEL DEFAULT(NONE) &
  !$OMP SHARED(x_mapped, w_mapped, integral, N, M, l, a) &
  !$OMP PRIVATE(j, k, i)
  !$OMP DO
  ! j,k -> n',n states
  do j = 1, M
     do k = 1, M
        ! i -> r_i, N nodes
        do i = 1, N
           integral(j, k) = integral(j, k) - &
                & w_mapped(i) * (2.0d0*a0/a) * &
                & ( int_1(j + k, x_mapped(i))  - int_1(j - k , x_mapped(i)) ) + & 
                & w_mapped(i) * l*(l+1) * (a0/a)**2 * &
                & ( int_2(j + k, x_mapped(i)) - int_2(j - k, x_mapped(i)) )
        end do
        if (j == k) then
           integral(j,k) = integral(j,k) + (pi * j * a0/a)**2
        end if
     end do
  end do
  !$OMP END DO
  !$OMP END PARALLEL
  
  print*, "======================================================"
  print*, "Valores calculados de H:"
 
  ! Comprobacion
  print*, "Hamiltonian", integral(2,4), integral(4,2)
  
  !_________________________________________________________________________________________

  print*, "======================================================"
  print*, "Comprobar simetría:"

  ! Verificar simetría de la submatriz
  do j = 1, M
     do k = 1, M
        if (abs(integral(j, k) - integral(k, j)) > 1.0d-12) then
           print *, "La matriz no es simétrica en (", j, ",", k, ")"
        end if
     end do
  end do

  !_________________________________________________________________________________________

  print*, "======================================================"
  print*, "Escritura de matriz integral.dat:"

  ! Guardar la submatriz en un archivo (formato de matriz)
  open(unit=10, file="integral.dat", form="unformatted", access="stream", status="replace")
  write(10) integral
  close(10)

  !_________________________________________________________________________________________

  ! Diagonalización con CUDA (GPU)
  !
  !print*, "======================================================" 
  !print*, "Ejecutando diagonalizacion con CUDA"
  !call system('./diag_cusolver')
  !
  !open(unit=11, file="eigenvalues.dat", form="unformatted", access="stream")
  !read(11) eigenvalues
  !close(11)
  !
  !open(unit=12, file="eigenvectors.dat", form="unformatted", access="stream")
  !read(12) eigenvectors
  !close(12)
  
  ! Diagonalización con LAPACK (CPU)
  
  print*, "======================================================" 
  print*, "Ejecutando diagonalizacion con LAPACK (CPU)" 
  
  lwork  = -1 !solicita el tamaño optimo
  liwork = -1
  allocate(work(1), iwork(1))
  call dsyevd('V', 'U', M, integral, M, eigenvalues, work, lwork, iwork, liwork, info)
  lwork  = nint(work(1))
  liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), iwork(liwork))
  call dsyevd('V', 'U', M, integral, M, eigenvalues, work, lwork, iwork, liwork, info)  
  deallocate(work, iwork)
  
  if (info /= 0) then
     print *, "Error en dsyevd. info = ", info
  else
     print *, "Diagonalización exitosa"
  end if

  print*, "Valores y vectores propios cargados. Comprobando."

  !_________________________________________________________________________________________

  print*, "======================================================"
  print*, "Valores propios"

  do i = 1, 6!30
     ! Imprimir los primeros 10 valores propios
     print *, eigenvalues(i)  
  end do  
  
  !_________________________________________________________________________________________
  
  print*, "======================================================"
  print*, "Calculando dominio [0,1]"
  print*, "n_ puntos"

  deallocate(x,w)
  deallocate(x_mapped)
  deallocate(w_mapped)

  allocate(x(n_),w(n_))
  allocate(x_mapped(n_))
  allocate(r_mapped(n_), phi_mapped(n_), theta_mapped(n_))
  allocate(w_mapped(n_), w__mapped(n_),  w___mapped(n_))

  ! Quadrature

  ! Calcular 'N' nodos 'x' y pesos 'w' en el intervalo [0,1]
  call gauss_legendre_nodes_weights(n_, x, w)
  
  !$OMP PARALLEL DO DEFAULT(NONE) &
  !$OMP SHARED(x, w, x_mapped, w_mapped, n_) &
  !$OMP PRIVATE(i)
  do i = 1, n_
     ! Intervalo [0,1]
     x_mapped(n_ - i + 1) = 0.5d0 * (1.0d0 + x(i))
     w_mapped(n_ - i + 1) = 0.5d0 * w(i)
  end do
  !$OMP END PARALLEL DO
  print*, "X Mapped:    ", x_mapped(1), x_mapped(n_)
  print*, "W Mapped:    ", w_mapped(1), w_mapped(n_)

  print*, "======================================================"
 
  ! Transformacion del dominio [0,1] -> [0,a_adim]
  !$OMP PARALLEL DO DEFAULT(NONE) &
  !$OMP SHARED(x, w, r_mapped, phi_mapped, theta_mapped, w_mapped, w__mapped, w___mapped, n_, a_adim) &
  !$OMP PRIVATE(i)
  do i = 1, n_
     ! Nodos y pesos en [0,a_adim] for r_mapped,     w_mapped
     r_mapped(n_ - i + 1)   = a_adim * 0.5d0 * (1.0d0 + x(i)) 
     w_mapped(n_ - i + 1)   = a_adim * 0.5d0 * w(i)
     ! Nodos y pesos en [0,2 * pi] for phi_mapped,   w__mapped
     phi_mapped(n_-i + 1)   = 2 * pi * 0.5d0 * (1.0d0 + x(i)) 
     w__mapped(n_- i + 1)   = 2 * pi * 0.5d0 * w(i) 
     ! Nodos y pesos en [0,pi]     for theta_mapped, w___mapped
     theta_mapped(n_-i + 1) =   pi   * 0.5d0 * (1.0d0 + x(i)) 
     w___mapped(n_- i + 1)  =   pi   * 0.5d0 * w(i)  
  end do
  !$OMP END PARALLEL DO

  ! Comprobacion
  print*, "Transformación del dominio [0,1] -> [0,a_adim]"
  print*, "n_ puntos"
  print*, "R Mapped:    ", r_mapped(1),     r_mapped(n_)
  print*, "W Mapped:    ", w_mapped(1),     w_mapped(n_)
  print*, ""
  print*, "Transformación del dominio [0,1] -> [0,2pi]"
  print*, "n_ puntos"
  print*, "Phi Mapped:  ", phi_mapped(1),   phi_mapped(n_)
  print*, "W__ Mapped:  ", w__mapped(1),    w__mapped(n_)
  print*, ""
  print*, "Transformación del dominio [0,1] -> [0,pi] "
  print*, "n_ puntos"
  print*, "Theta Mapped:", theta_mapped(1), theta_mapped(n_)
  print*, "W___ Mapped: ", w___mapped(1),   w___mapped(n_) 

  !_________________________________________________________________________________________

  print*, "======================================================"
  print*, "Construcción de función de onda:"

  ! Calculo de psi_r(r,l)
  psi_r = 0
  ! j -> n state
  do j = 1, M
     ! i -> r_i, N nodes
     do i = 1, n_
        psi_r(i) = psi_r(i) + integral(j,n_state) * sqrt(2.0d0/a_adim) * sin(j * pi * r_mapped(i) / a_adim) / r_mapped(i)
     end do
  end do

  print*, "psi_r(r)         computed"

  ! Calculo de Y_lm
  ! j -> theta_j, N nodes
  do j = 1, n_
     ! k -> phi_k, N nodes
     do k = 1, n_
        Ylm(j,k) = Sphe_Harm(theta_mapped(j), phi_mapped(k), l, ml)
     end do
  end do

  print*, "Ylm(theta,phi)   computed"
  
  ! Construir la funcion de onda
  !$OMP PARALLEL DEFAULT(NONE) &
  !$OMP SHARED(psi, psi_r, Ylm, r_mapped, phi_mapped, theta_mapped, n_) &
  !$OMP PRIVATE (i,j,k)
  !$OMP DO
  ! i -> r_j
  do i = 1, n_
     ! j -> theta_j
     do j = 1, n_
        ! k -> phi_k
        do k = 1, n_
           psi(i,j,k) = psi_r(i) * Ylm(j,k)
        end do
     end do
  end do
  !$OMP END DO
  !$OMP END PARALLEL
  
  print*, "psi(r,theta,phi) computed"

  !_________________________________________________________________________________________

  print*, "======================================================"
  print*, "Calculo de norma de la función de onda"

  ! Normalizar la función de onda
  norm = 0.0d0
  ! i -> r_i
  !do i = 1, n_
     ! j -> theta_j
     do j = 1, n_
        ! k -> phi_k
        do k = 1, n_
           norm = norm + &
                & w__mapped(j) * w___mapped(k) * &
                & abs(Ylm(j,k))**2 * sin(theta_mapped(j)) 
        end do
     end do
  !end do

  print*, "Calcular norma", norm, sqrt(norm)
  !psi = psi / sqrt(norm)
  
  
  !_________________________________________________________________________________________
  
  ! Comprobar la normalización
  norm = 0.0d0
  ! i -> r_i
  do i = 1, n_
     ! j -> theta_j
!     do j = 1, n_
        ! k -> phi_k
!        do k = 1, n_
           norm = norm + w_mapped(i) * abs(psi_r(i))**2 * r_mapped(i)**2 !* sin(theta_mapped(j)) 
                !& abs(psi(i,j,k))**2 * r_mapped(i)**2 * sin(theta_mapped(j)) 
!        end do
!     end do
  end do

  print*, "Calcular norma", norm, sqrt(norm)

  !_________________________________________________________________________________________

  print*, "======================================================"
  print*, "Comprobar normalización de vectores propios:"

  ! Comprobar normalizacion vectores propios
  do j = 1, 5
     norm = 0.0d0
     do i = 1, M
        norm = norm + abs(integral(i,j))**2  ! Producto punto del vector consigo mismo
     end do
     print *, "Norma del vector propio ", j, ": ", sqrt(norm)
  end do
    
  !_________________________________________________________________________________________

  print*, "======================================================"
  print*, "Calcular densidad de probabilidad:"
  
  ! Calculo de la densidad de probabilidad
     
  
  open(unit=21, file="density.dat", status="replace")

  !!$OMP PARALLEL DEFAULT(NONE) &
  !!$OMP SHARED(psi, r_mapped, theta_mapped, phi_mapped, n_, prob) &
  !!$OMP PRIVATE (i,j,k)
  !!$OMP DO

  ! i -> r_i, N nodes 
  do i = 1, n_
     ! j -> theta_j, N nodes
     do j = 1, n_
        ! k -> phi_k, N nodes
        do k = 1, n_ 
           prob = abs(psi(i,j,k))**2
           x_ = r_mapped(i) * cos(phi_mapped(k)) * sin(theta_mapped(j))
           y_ = r_mapped(i) * sin(phi_mapped(k)) * sin(theta_mapped(j))
           z_ = r_mapped(i) * cos(theta_mapped(j))
           write(21,*) x_, y_, z_, prob
           !write(21,*) r_mapped(i), theta_mapped(j), phi_mapped(k), prob
        end do
     end do
  end do

  !!$OMP END DO
  !!$OMP END PARALLEL

  close(21)
  
  print *, "Datos guardados en density.dat", r_mapped(n_)
  
  !_________________________________________________________________________________________
  
  
  ! Liberar memoria
  deallocate(x, w, integral, x_mapped, w_mapped, r_mapped, theta_mapped, w__mapped, phi_mapped, w___mapped, eigenvalues, Ylm)
  
contains
  
  !_________________________________________________________________________________________
  
  !Función de las integrales a calcular

  function int_1(m,x) result(l_1)
    implicit none
    real(8), intent(in) :: x
    integer, intent(in) :: m
    real(8) :: l_1
    l_1 = (1-cos(m * pi * x)) / x
  end function int_1
  
  function int_2(m,x) result(l_2)
    implicit none
    real(8), intent(in) :: x
    integer, intent(in) :: m
    real(8) :: l_2
    l_2 = (1-cos(m * pi * x)) / x**2
  end function int_2

  !_________________________________________________________________________________________
  
end program par_hydrogen
