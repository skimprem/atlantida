! PROLET: error state.
!
! The original stopped the program (STOP, STOP666) on errors, which also kills
! the Python interpreter when PROLET is called from the module mprolet; a few
! of its error exits were commented out, so that a truncated PROLET.GRW made
! it loop forever.  Now a routine that finds an error calls RAISE and returns;
! its callers check FAILED() and return as well, up to PROLET, which closes
! its files and returns.  The CLI prints the message and exits with status 1,
! the Python wrapper raises an exception.
module prolet_errors
   implicit none
   private
   public :: raise, failed, clear_error, error_code, error_message

   ! 0 - no error; 1 - invalid input data or parameters; 2 - file not found
   ! or cannot be opened; 3 - read error or unexpected end of file;
   ! 4 - not implemented
   integer(4), save :: error_code = 0
   character(512), save :: error_message = ' '

contains

   ! Records the error; the first one is kept.
   subroutine raise(text, code)
      character(*), intent(in) :: text
      integer(4), intent(in), optional :: code
      if (error_code /= 0) return
      error_code = 1
      if (present(code)) error_code = code
      error_message = text
   end subroutine

   logical(4) function failed()
      failed = error_code /= 0
   end function

   subroutine clear_error()
      error_code = 0
      error_message = ' '
   end subroutine

end module prolet_errors
