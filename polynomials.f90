module polynomials
  implicit none
contains

  !_________________________________________________________________________________________

  ! Calculo de los polinomios de Hermite con su relacion de recurrencia

  function hermite(n,x) result(Hn)
    integer, intent(in) :: n
    real(8), intent(in) :: x
    real(8) :: Hn,Hn1,Hn2
    integer :: i

    ! Caso base
    if (n < 0) then
       Hn = 0.0d0
       return
    else if(n == 0) then
       Hn = 1.0d0
       return
    else if(n == 1) then
       Hn = 2.0d0 * x
       return
    end if

    ! Relacion de recurrencia para n >= 2
    Hn2 = 1.0d0
    Hn1 = 2.0d0 * x

    do i = 2, n
       Hn = 2.0d0 * x * Hn1 - 2.0d0 * n * Hn2
       Hn2 = Hn1
       Hn1 = Hn
    end do

  end function hermite
  
  !_________________________________________________________________________________________

  ! Calculo de los polinomios generalizados de Laguerre con su relación de recurrencia
  
  function laguerre_aso(n, alpha, x) result(Ln)
    integer, intent(in) :: n, alpha
    real(8), intent(in) :: x
    real(8) :: Ln,Ln1,Ln2
    integer :: i
    
    ! Casos base
    if (n < 0) then
       Ln = 0.0d0
       return
    else if (n == 0) then
       Ln = 1.0d0
       return
    else if (n == 1) then
       Ln = 1.0d0 + alpha - x
       return
    end if
    
    ! Relacion de recurrencia para n >= 2
    Ln2 = 1.0d0                    ! L_0^k(x)
    Ln1 = 1.0d0 + alpha - x        ! L_1^k(x)
    
    do i = 2, n
       Ln = ((2*i - 1 + alpha - x) * Ln1 - (i -1 + alpha) * Ln2) / real(i, kind=8)
       Ln2 = Ln1
       Ln1 = Ln
    end do
    
  end function laguerre_aso


  !_________________________________________________________________________________________

  
  !Calculo de los polinomios generalizados de Legendre con su relación de recurrencia
  recursive function legendre_aso(l, m, x) result(Plm)
    ! Variables
    integer, intent(in) :: l    ! Grado
    integer, intent(in) :: m    ! Orden
    real(8), intent(in) :: x    ! Valor de evaluacion
    real(8) :: Plm, Plm2, Plm1  ! Polinomio P_l, P_{l-1}, P_{l-2} 
    integer :: i                ! Contador
    ! Auxiliares
    real(8) :: factor, dfact    ! Factorial, doble factorial
    integer :: m_abs            ! Orden absoluto

    m_abs = abs(m)
    ! Caso nulo
    if (l < m_abs) then
       Plm = 0.0d0
       return
    end if
    
  !_______________________________________________
    
    ! Caso m negativo: aplicar la paridad
    if (m < 0 .and. m_abs < l) then
       factor = (-1.0d0)**m_abs * factorial(l - m_abs) / factorial(l + m_abs)
       Plm = factor * legendre_aso(l, m_abs, x)
       return
    end if
    
  !_______________________________________________

    ! Caso base Plm(m,m,x)
    ! Es el caso más bajo en el que 'l = m'
    Plm   = 1.0d0
    dfact = 1.0d0 ! Doble factorial
    ! El ciclo cumple la m-esima potencia y construye el doble factorial
    do i = 1, m
       Plm = (-1) * Plm * dfact * sqrt(1.0d0 - x**2)
       dfact = dfact + 2.0d0
    end do
    
    if (l == m) return
    
  !_______________________________________________
    
    ! Caso dos Plm(m+1,m,x)
    ! Es el siguiente caso donde 'l = m+1'
    Plm1 = x * real(2*m + 1, kind=8) * Plm
    
    if (l == m + 1) then
       Plm = Plm1
       return
    end if
    
  !_______________________________________________
    
    ! Caso general Plm(m+2,m,x)
    ! Caso donde 'l = m+2'
    Plm2 = Plm       ! Pm(m,m,x)
    Plm  = Plm1      ! Pm(m+1,m,x)
    
    do i = m + 2, l
       Plm1 = (real(2*i - 1, kind=8)*x*Plm - real(i + m - 1, kind=8)*Plm2) / real(i - m, kind=8)
       Plm2 = Plm
       Plm = Plm1
    end do

  end function legendre_aso

  ! Funcion derivadas de polinomio de Legendre orden m = 0
  
  function legendre_l_d(l,x) result(dPl)
    integer, intent(in) :: l
    real(8), intent(in) :: x
    real(8) :: dPl

    if (abs(abs(x) - 1) < 1.0d-12) then
       dPl = 0.5d0 * l * (l+1) !* x**(l+1)
    else
       dPl = l * (x * legendre_aso(l,0,x) - legendre_aso(l-1,0,x)) / (x**2 - 1.0d0)
    end if
    
  end function legendre_l_d

  ! Funcion n zeros funciones Legendre P_l orden l
  function legendre_zeros(n,l) result(zeros)

    implicit none
    real(8), parameter :: tol = 1.0d-12, pi = 4.0d0*atan(1.0d0)
    integer, intent(in) :: n, l
    integer :: i
    real(8) :: x, x_n, P_l, dP_l
    real(8), dimension(1:n) :: zeros

    zeros = 0.0d0
    
    do i = 1, n
       
       ! Aproximacion inicial i-esimo zero
       x = cos(pi * (i - 0.25d0) / (n + 0.5d0))
       
       ! Encontrar ceros Legendre orden l, m = 0
       do
          P_l  = legendre_aso(l, 0, x)
          dP_l = legendre_l_d(l, x)
          
          ! Evitar divisiones por 0
          if (abs(dP_l) < tol) exit

          ! Metodo de Newton
          x_n = x - P_l / dP_l
          
          ! Tolerancia
          if (abs(x_n - x) < tol) exit
          x = x_n
       end do
       
       ! Almacenar cero 
       zeros(i) = x
       
    end do
    
  end function legendre_zeros

  !_________________________________________________________________________________________
  
  function Sphe_Harm(theta, phi, l, ml) result(Ylm)

    implicit none

    real(8), intent(in)     :: theta, phi  
    integer, intent(in)     :: l,ml
    complex(8)              :: Ylm  
    real(8)                 :: A_y
    real(8), parameter      :: pi = 4.0d0*atan(1.0d0)
    complex(8), parameter   :: i_ = (0.0d0,1.0d0)

    !Armónicos esfericos
    
    A_y = sqrt( (2 * l + 1) / (4.0d0 * pi) * factorial(l-ml) / factorial(l+ml) )
    Ylm = A_y * legendre_aso( l , ml , cos(theta) ) * exp(i_ * ml * phi)
     
  end function Sphe_Harm


  !_________________________________________________________________________________________

  ! Funcion n zeros funciones Bessel j_l orden l
  function bessel_zeros(n,l) result(zeros)

    implicit none
    real(8), parameter  :: tol = 1.0d-12, pi = 4.0d0*atan(1.0d0)
    integer, intent(in) :: n, l
    !real(8), intent(in) :: j_l
    integer :: count
    !real(8) :: x, x_n, dj_l
    real(8) :: x, x_n, j_l, dj_l
    real(8), dimension(1:n) :: zeros
  
    count = 0
    zeros = 0.0d0

    ! Regla empirica estimación inicial
    if (l <= 20)then
       x = 2.82141+1.15859*l
    else
       !Para ordenes grandes se aproxima a la función Airy
       x = l + 1.85576d0 * l**(1.0d0/3.0d0) + 1.03315d0 / l**(1.0d0/3.0d0)
    end if
    
    do while (count < n )   
       ! Encontrar ceros Bessel orden l
       do
          j_l   = bessel_jn(l, x)
          dj_l  = bessel_jn_d(l, x)
          ! Evitar divisiones por 0
          if (abs(dj_l) < tol) exit      
          ! Metodo de Newton
          x_n = x - j_l / dj_l
          ! Tolerancia
          if (abs(x_n - x) < tol) exit   ! Tolerancia
          x = x_n
       end do
       
       ! Almacenar cero y actualizar x
       if (x > 0 )then !.and. x < xmax) then

          count = count + 1
          zeros(count) = x        
          
          ! Regla empirica ajustada para el incremento
          if (l <= 150) then
             x = x + pi + max( (0.0972d0 + 0.0679d0*l - 0.000354d0*l**2)/max(1, count), 0.0d0)
          else
             x = x + pi + max( (1.2d0 * l**(1.0d0/3.0d0)) / max(1, count), 0.0d0)
          end if
          !original          
          !x = x + pi + max( (0.0972d0 + 0.0679d0*l - 0.000354d0*l**2)/max(1, count), 0.0d0)       
       end if       
    end do
  end function bessel_zeros

  ! Funcion derivadas funcion Bessel orden j
  function bessel_jn_d(l, x) result(dj_l)
    integer, intent(in) :: l
    real(8), intent(in) :: x
    real(8) :: j_l, j_l1, dj_l
    j_l  = bessel_jn(l, x)
    j_l1 = bessel_jn(l + 1, x)
    dj_l = (l / x) * j_l - j_l1
  end function bessel_jn_d
  


  !_________________________________________________________________________________________
  
  
  ! Función factorial para los coeficientes
  function factorial(n) result(fact)
    integer, intent(in) :: n
    integer :: fact, i
    
    if (n < 0) then
       print*, "Error: Factorial no definido para negativos"
       stop
    end if
    
    fact = 1
    do i = 2, n
       fact = fact * i
    end do
  end function factorial

end module polynomials
