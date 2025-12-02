module quadrature
  use polynomials
  implicit none
contains

  !_________________________________________________________________________________________

  ! Calculo de nodos y pesos para integrales con funciones de Bessel
  
  subroutine gauss_bessel_nodes_weights(n, x, w)
    !implicit none
    integer, intent(in) :: n
    real(8), intent(out) :: x(n), w(n)
    integer :: i
    real(8) :: r

    ! Interval
    r = 1.0d0
    ! Nodos
    x = bessel_zeros(n,n)

    do i = 1, n
       ! Peso
       w(i) = 2 / (r**2 * bessel_jn(n+1, x(i))**2) 
    end do
    
      
  end subroutine gauss_bessel_nodes_weights

  !_________________________________________________________________________________________

  ! Calculo de nodos y pesos para integrales con funciones de Legendre

  subroutine gauss_legendre_nodes_weights(n, x, w)
    !implicit none
    integer, intent(in) :: n
    real(8), intent(out) :: x(n), w(n)
    integer :: i

    ! Nodos
    x = legendre_zeros(n,n)
    
    !$OMP PARALLEL DO PRIVATE(i)
    do i = 1, n
       ! Peso
       w(i) = 2.0d0 / ((1.0d0 - x(i)**2) * legendre_l_d(n, x(i))**2)
    end do
    !$OMP END PARALLEL DO
   
  end subroutine gauss_legendre_nodes_weights

  ! Si n es muy grande tal que se necesite paralelizar el mapeo de x_n to x y w_n to w se hace lo siguiente (quitando _)
  !_$_OMP PARALLEL DO PRIVATE(i)
  !_$_OMP END PARALLEL DO


  
  !subroutine gauss_legendre_nodes_weights(n, x, w, a, b)
  !  !implicit none
  !  integer, intent(in) :: n
  !  real(8), intent(in) :: a, b
  !  real(8), intent(out) :: x(n), w(n)
  !  real(8) :: x_n(n), w_n(n)
  !  integer :: i

  !  ! Nodos
  !  x_n = legendre_zeros(n,n)
  !  
  !  !$OMP PARALLEL DO PRIVATE(i)
  !  do i = 1, n
  !     ! Peso
  !     w_n(i) = 2.0d0 / ((1.0d0 - x_n(i)**2) * legendre_l_d(n, x_n(i))**2)
  !  end do
  !  !$OMP END PARALLEL DO

  !  ! Transformación al intervalo [0,a] invirtiendo el orden con x(n - i + 1)
  !  do i = 1, n
  !     x(n - i + 1) = 0.5d0 * ( x_n(i)*(b - a) + (a + b) )
  !     w(n - i + 1) = 0.5d0 * w_n(i) * (b - a)
  !  end do
  ! 
  !end subroutine gauss_legendre_nodes_weights

  !! Si n es muy grande tal que se necesite paralelizar el mapeo de x_n to x y w_n to w se hace lo siguiente (quitando _)
  !!_$_OMP PARALLEL DO PRIVATE(i)
  !!_$_OMP END PARALLEL DO
  
  !_________________________________________________________________________________________

end module quadrature
  
