module physical_constants

  implicit none
  
  !Matematicas
  real(8),parameter :: pi  = 4.0d0*atan(1.0d0)

  !Constantes universales

  real(8),parameter :: c    = 299792458.0d0
  real(8),parameter :: mu0  = 1.25663706d-6
  real(8),parameter :: e0   = 8.8541878d-12
  real(8),parameter :: G    = 6.67408d-11
  real(8),parameter :: hp    = 6.62807d-34
  real(8),parameter :: hbar = hp/(2*pi)

  !Electromagneticas

  real(8),parameter :: e    = 1.6021766d-19

  !Atómicas

  real(8),parameter :: me   = 9.1093835d-31  
  real(8),parameter :: mp   = 1.6726218d-27  
  real(8),parameter :: mn   = 1.6749274d-27
  real(8),parameter :: a0   = 5.2917721d-11  

  
end module physical_constants
