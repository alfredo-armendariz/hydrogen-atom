module vectores

  !Modulo para utilizar vectores en física
  implicit none
contains

  ! Vector
  function vector(x,y,z)
    implicit none
    real(8) :: x,y,z
    real(8), dimension(3) :: vector
    vector(1) = x
    vector(2) = y
    vector(3) = z
    
  end function vector


  ! Magnitud
  function mag(v)
    implicit none
    real(8),dimension(3) :: v
    real(8) :: mag
    mag = sqrt( v(1)**2 + v(2)**2 + v(3)**2 )

  end function mag


  ! Producto cruz
  function cross(a,b)
    implicit none
    real(8),dimension(3) :: a,b
    real(8),dimension(3) :: cross
    real(8) :: e(3,3,3)
    integer :: i,j,k
    e = 0
    e(1,2,3) = 1
    e(2,3,1) = 1
    e(3,1,2) = 1
    e(1,3,2) = -1
    e(2,1,3) = -1
    e(3,2,1) = -1

    cross = 0.0d0

    do k = 1 ,3
       do j = 1, 3
          do i = 1,3
             cross(k) = cross(k) + a(i) * b(j) * e(i,j,k)
          end do
       end do
    end do
    
  end function cross


  ! Producto punto
  function dot(a,b)
    implicit none
    real(8),dimension(3) :: a,b
    real(8) :: dot
    dot = sqrt( a(1)*b(1) + a(2)*b(2) + a(3)*b(3) )
    
  end function dot
  
end module vectores
