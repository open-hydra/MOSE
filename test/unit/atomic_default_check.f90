!> @brief The value of atomic-output that a run takes, from input.ini or from MOSE_atomic_default: the driver of
!>        OutputFiles.AtomicOutput (checks/output-files/atomic-output).
!>
!> Sets MOSE_atomic_default to its first argument, as a program that runs MOSE (hydra) does before the set-up, reads
!> the input.ini of the working directory as the set-up does (Read_Inifile) and writes the value that the run takes:
!>     atomic-output <value>
program MOSE_atomic_default_check
  use MOSE_Config_Types_m, only: obj_io, MOSE_atomic_default
  use MOSE_Read_Ini,       only: Read_Inifile
  use MOSE_Mod_MPI,        only: mpi_init_env, mpi_finalize_env
  implicit none
  character(len=64) :: value

  call mpi_init_env()
  call get_command_argument(1, value)
  MOSE_atomic_default = trim(value)
  call Read_Inifile()
  write(*,'(A)') ' atomic-output '//trim(obj_io%atomic_output)
  call mpi_finalize_env()

end program MOSE_atomic_default_check
