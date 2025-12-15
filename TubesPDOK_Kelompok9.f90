!========================================================================================
! EOS80_INTEGRATED.f90
! PROGRAM UTAMA UNTUK SEMUA PERHITUNGAN SIFAT AIR LAUT (EOS-80/PSS-78) DENGAN MENU
!========================================================================================

MODULE PSS78_COEFFICIENTS
  IMPLICIT NONE
  REAL, PARAMETER :: A(6) = (/ 0.0080, -0.1692, 25.3851, 14.0941, -7.0261, 2.7081 /)
  REAL, PARAMETER :: B(6) = (/ 0.0005, -0.0056, -0.0066, -0.0375, 0.0636, -0.0144 /)
  REAL, PARAMETER :: C(5) = (/ 0.6766097, 2.00564E-2, 1.104259E-4, -6.9698E-7, 1.0031E-9 /)
  REAL, PARAMETER :: D(4) = (/ 3.426E-2, 4.464E-4, 4.215E-1, -3.107E-3 /)
  REAL, PARAMETER :: E(3) = (/ 2.070E-5, -6.370E-10, 3.989E-15 /)
END MODULE PSS78_COEFFICIENTS


PROGRAM EOS80_INTEGRATOR
  USE PSS78_COEFFICIENTS, ONLY: A, B, C, D, E ! Mengakses koefisien PSS-78
  IMPLICIT NONE
  INTEGER :: choice  ! Pilihan menu user
  LOGICAL :: running = .TRUE.
  INTEGER, PARAMETER :: DP = KIND(1.0D0)

  ! === LOOP UTAMA UNTUK MENU ===
  DO WHILE (running)
    
    ! --- Menampilkan Menu ---
    PRINT *
    PRINT *, "=============================================================================="
    PRINT *, " 🌊 MENU PERHITUNGAN SIFAT AIR LAUT (9 PROGRAM INTEGRATED)"
    PRINT *, "=============================================================================="
    PRINT *, " 1. [PSS-78] Salinitas dari Rasio Konduktivitas (R -> S)"
    PRINT *, " 2. [PSS-78] Rasio Konduktivitas dari Salinitas (S -> R)"
    PRINT *, " 3. [EOS-80] Densitas, Sigma-t, dan Volume Spesifik"
    PRINT *, " 4. [PDOK 4] Kedalaman dari Tekanan & Lintang"
    PRINT *, " 5. [UNESCO] Suhu Titik Beku (Freezing Point)"
    PRINT *, " 6. [UNESCO] Panas Spesifik Air Laut (Specific Heat, Cp)"
    PRINT *, " 7. [UNESCO] Laju Penurunan Adiabatik Suhu (ATG)"
    PRINT *, " 8. [UNESCO] Suhu Potensial (Potential Temperature)"
    PRINT *, " 9. [UNESCO] Kecepatan Suara di Air Laut (Sound Speed)"
    PRINT *, " 0. EXIT PROGRAM"
    PRINT *, "------------------------------------------------------------------------------"
    WRITE (*, '(A)', ADVANCE="NO") " Pilih opsi (0-9): "
    
    ! --- Menerima Input User ---
    READ *, choice
    
    SELECT CASE (choice)
    CASE (1)
        CALL PGM_SALINITY_FROM_R()
    CASE (2)
        CALL PGM_R_FROM_SALINITY()
    CASE (3)
        CALL PGM_DENSITY_SIGMAT_V()
    CASE (4)
        CALL PGM_DEPTH_CALCULATOR()
    CASE (5)
        CALL PGM_FREEZING_POINT()
    CASE (6)
        CALL PGM_SPECIFIC_HEAT()
    CASE (7)
        CALL PGM_ADIABATIC_LAPSE_RATE()
    CASE (8)
        CALL PGM_POTENTIAL_TEMPERATURE()
    CASE (9)
        CALL PGM_SOUND_SPEED()
    CASE (0)
        running = .FALSE.  ! Menghentikan loop
        PRINT *
        PRINT *, "Program diakhiri. Terima kasih!"
    CASE DEFAULT
        PRINT *, "Pilihan tidak valid. Silakan coba lagi."
    END SELECT
    
    IF (running) PRINT * ! Baris kosong agar output bersih
  END DO

CONTAINS
  
  ! =========================================================================
  ! 1. PSS-78: SALINITAS DARI RASIO KONDUKTIVITAS (R -> S)
  ! =========================================================================
  SUBROUTINE PGM_SALINITY_FROM_R()
    USE PSS78_COEFFICIENTS, ONLY: A, B, C, D, E
    IMPLICIT NONE
    INTEGER :: N, i
    REAL, ALLOCATABLE :: R(:), T(:), P(:), S(:)

    PRINT *, 'PROGRAM PERHITUNGAN SALINITAS (PSS-78)'
    PRINT *, 'Masukkan jumlah data (N):'; READ *, N
    ALLOCATE(R(N), T(N), P(N), S(N))

    CALL INPUT_DATA('rasio konduktivitas (R)', N, R)
    CALL INPUT_DATA('suhu (°C)', N, T)
    CALL INPUT_DATA('tekanan (dbar)', N, P)

    DO i = 1, N
        S(i) = SALINITY(R(i), T(i), P(i))
    END DO

    PRINT *, '------------------------------------------------------------'
    PRINT *, '    R (ratio)      T (C)      P (dbar)      Salinitas (PSS-78)'
    PRINT *, '------------------------------------------------------------'
    DO i = 1, N
        WRITE(*,'(4F14.5)') R(i), T(i), P(i), S(i)
    END DO
    DEALLOCATE(R, T, P, S)
  END SUBROUTINE PGM_SALINITY_FROM_R

  REAL FUNCTION SALINITY(R, T, P)
    USE PSS78_COEFFICIENTS, ONLY: A, B, C, D, E
    IMPLICIT NONE
    REAL, INTENT(IN) :: R, T, P
    REAL :: RT, RP, RT35, T2, T3, T4, DT, Rhalf, R1, R3_2, R2, R5_2, S0, DS
    T2 = T*T; T3 = T2*T; T4 = T2*T2
    RT35 = C(1) + C(2)*T + C(3)*T2 + C(4)*T3 + C(5)*T4
    RP = 1.0 + P * ( (D(1) + D(2)*T + D(3)*T2 + D(4)*T3) / (1.0 + E(1)*T + E(2)*T2 + E(3)*T3) )
    RT = R / (RT35 * RP)
    Rhalf = SQRT(RT); R1 = RT; R3_2 = RT * Rhalf; R2 = RT * RT; R5_2 = R2 * Rhalf
    S0 = A(1) + A(2)*Rhalf + A(3)*R1 + A(4)*R3_2 + A(5)*R2 + A(6)*R5_2
    DT = T - 15.0
    DS = (DT / (1.0 + 0.0162*DT)) * ( B(1) + B(2)*Rhalf + B(3)*R1 + B(4)*R3_2 + B(5)*R2 + B(6)*R5_2 )
    SALINITY = S0 + DS
    IF (SALINITY < 0.0) SALINITY = 0.0
  END FUNCTION SALINITY


  ! =========================================================================
! 2. PSS-78: RASIO KONDUKTIVITAS DARI SALINITAS (S -> R) - KOREKSI
! =========================================================================
SUBROUTINE PGM_R_FROM_SALINITY()
  IMPLICIT NONE
  INTEGER :: N, i
  REAL, ALLOCATABLE :: S(:), T(:), P(:), R(:)

  PRINT *, 'PROGRAM KONVERSI SALINITAS -> KONDUKTIVITAS (PSS-78)'
  PRINT *, 'Masukkan jumlah data N:'; READ *, N
  ALLOCATE(S(N), T(N), P(N), R(N))

  CALL INPUT_TRIPLE_DATA('S (psu), T (degC), P (dbar)', N, S, T, P)

  DO i = 1, N
    CALL SAL_TO_CND(S(i), T(i), P(i), R(i))
  END DO

  PRINT *, '--------------------------------------------------------'
  PRINT *, '      S(psu)       T(C)       P(dbar)       R (ratio)'
  PRINT *, '--------------------------------------------------------'
  DO i = 1, N
    WRITE(*,'(4F12.5)') S(i), T(i), P(i), R(i)
  END DO
  DEALLOCATE(S, T, P, R)
END SUBROUTINE PGM_R_FROM_SALINITY

SUBROUTINE SAL_TO_CND(S, T, P, R)
  IMPLICIT NONE
  REAL, INTENT(IN)  :: S, T, P
  REAL, INTENT(OUT) :: R
  REAL :: rt, sal_est, dSdRt, rt_old
  INTEGER :: i
  
  
  rt = SQRT(MAX(0.0, S / 35.0))
  DO i = 1, 12
    sal_est = SAL_FORWARD(rt, T)
    dSdRt   = SAL_DERIV(rt, T)
    IF (ABS(dSdRt) < 1.0e-10) EXIT
    rt_old = rt
    rt = rt + (S - sal_est) / dSdRt
    IF (rt < 0.0) rt = 0.0
    IF (ABS(rt - rt_old) < 1e-6) EXIT
  END DO
  CALL COMPUTE_R(rt, T, P, R)
END SUBROUTINE SAL_TO_CND

REAL FUNCTION SAL_FORWARD(rt, T)
  IMPLICIT NONE
  REAL, INTENT(IN) :: rt, T
  REAL :: Rt12, Rt1, Rt32, Rt2, Rt52, dT
  REAL :: a0,a1,a2,a3,a4,a5, b0,b1,b2,b3,b4
  Rt12 = rt; Rt1 = rt*rt; Rt32 = Rt1*rt; Rt2 = Rt1*Rt1; Rt52 = Rt2*rt
  dT = T - 15.0
  a0 = 0.0080; a1 = -0.1692; a2 = 25.3851; a3 = 14.0941; a4 = -7.0261; a5 = 2.7081
  b0 = 0.0005; b1 = -0.0056; b2 = -0.0066; b3 = -0.0375; b4 = 0.0636
  SAL_FORWARD = a0 + a1*Rt12 + a2*Rt1 + a3*Rt32 + a4*Rt2 + a5*Rt52 &
              + dT * ( b0 + b1*Rt12 + b2*Rt1 + b3*Rt32 + b4*Rt2 )
END FUNCTION SAL_FORWARD

REAL FUNCTION SAL_DERIV(rt, T)
  IMPLICIT NONE
  REAL, INTENT(IN) :: rt, T
  REAL :: Rt1, Rt12, Rt32, Rt2, da, db, dT  
  REAL :: a1,a2,a3,a4,a5, b1,b2,b3,b4
  Rt12 = rt; Rt1 = rt*rt; Rt32 = Rt1*rt; Rt2 = Rt1*Rt1
  dT = T - 15.0
  a1 = -0.1692; a2 = 25.3851; a3 = 14.0941; a4 = -7.0261; a5 = 2.7081
  b1 = -0.0056; b2 = -0.0066; b3 = -0.0375; b4 = 0.0636
  da = a1 + 2.0*a2*Rt12 + 3.0*a3*Rt1 + 4.0*a4*Rt32 + 5.0*a5*Rt2
  db = b1 + 2.0*b2*Rt12 + 3.0*b3*Rt1 + 4.0*b4*Rt32
  SAL_DERIV = da + dT * db
END FUNCTION SAL_DERIV

SUBROUTINE COMPUTE_R(rt, T, P, R)
  IMPLICIT NONE
  REAL, INTENT(IN) :: rt, T, P
  REAL, INTENT(OUT):: R
  REAL :: R0, Rt35, fP, RP
  REAL, PARAMETER :: a = -1.52899e-4, b = 1.16854e-8
  
  Rt35 = RT35_FUNC(T)
  R0 = rt*rt * Rt35
  fP = 1.0 + a*P + b*P*P
  IF (fP < 0.1) fP = 0.1
  IF (fP > 2.0) fP = 2.0
  RP = R0 * fP
  R = RP / Rt35
END SUBROUTINE COMPUTE_R

REAL FUNCTION RT35_FUNC(T)
  IMPLICIT NONE
  REAL, INTENT(IN) :: T
  REAL :: x
  x = T - 15.0
  RT35_FUNC = (((1.0031e-9*x - 6.9698e-7)*x + 1.104259e-4)*x + 2.00564e-2)*x + 0.6766097
END FUNCTION RT35_FUNC


! =========================================================================
! 3. EOS-80: DENSITAS, SIGMA-T, DAN VOLUME SPESIFIK - KOREKSI
! =========================================================================
SUBROUTINE PGM_DENSITY_SIGMAT_V()
  IMPLICIT NONE
  ! Tidak perlu lagi menggunakan DP
  INTEGER :: N, i
  ! Deklarasi sebagai REAL (REAL(4))
  REAL, ALLOCATABLE :: S(:), T(:), P(:), rho(:), v(:), sigmat(:) 
  REAL :: rho0, K
  
  PRINT *, 'PROGRAM PERHITUNGAN DENSITAS (EOS-80)'
  PRINT *, 'Masukkan jumlah data N:'; READ *, N
  ALLOCATE(S(N), T(N), P(N), rho(N), v(N), sigmat(N))

  ! INPUT_TRIPLE_DATA menggunakan REAL, jadi ini sudah cocok
  CALL INPUT_TRIPLE_DATA('S (psu), T (degC), P (dbar)', N, S, T, P)

  PRINT *, "====================================================================================="
  PRINT *, " No   S(psu)   T(C)   P(dbar)   Density(kg/m3)  Sigma-t(rho0-1000)  Specific Volume(v)"
  PRINT *, "-------------------------------------------------------------------------------------"

  DO i = 1, N
    ! CATATAN PENTING: Semua konstanta D0 HARUS diganti menjadi E0
    ! agar perhitungannya menggunakan REAL (REAL(4))
    
    ! --- Density at atmospheric pressure (rho0) ---
    rho0 = 999.842594E0 + 6.793952E-2*T(i) - 9.095290E-3*T(i)**2 + &
           1.001685E-4*T(i)**3 - 1.120083E-6*T(i)**4 + 6.536332E-9*T(i)**5 + &
           S(i)*(0.824493E0 - 4.0899E-3*T(i) + 7.6438E-5*T(i)**2 - 8.2467E-7*T(i)**3 + 5.3875E-9*T(i)**4) + &
           S(i)**1.5 * (-5.72466E-3 + 1.0227E-4*T(i) - 1.6546E-6*T(i)**2) + &
           S(i)**2 * 4.8314E-4

    ! --- Secant bulk modulus K(P) ---
    K = 19652.21E0 + 148.4206E0*T(i) - 2.327105E0*T(i)**2 + 1.360477E-2*T(i)**3 - &
        5.155288E-5*T(i)**4 + &
        S(i)*(54.6746E0 - 0.603459E0*T(i) + 1.09987E-2*T(i)**2 - 6.1670E-5*T(i)**3) + &
        S(i)**1.5*(7.944E0 + 1.6483E-2*T(i) - 5.3009E-4*T(i)**2) + &
        (3.239908E0 + 1.43713E-3*T(i) + 1.16092E-4*T(i)**2 - 5.77905E-7*T(i)**3)*P(i) + &
        (2.2838E-3 - 1.0981E-5*T(i) - 1.6078E-6*T(i)**2)*P(i)**2 + &
        1.91075E-4 * P(i)**3

    rho(i) = rho0 / (1.0E0 - P(i) / K)
    v(i) = 1.0E0 / rho(i) 
    sigmat(i) = rho0 - 1000.0E0 

    WRITE(*,"(I3, 3F8.3, F16.4, F18.4, F20.8)") i, S(i), T(i), P(i), rho(i), sigmat(i), v(i)
  END DO
  PRINT *, "====================================================================================="
  DEALLOCATE(S, T, P, rho, v, sigmat)
END SUBROUTINE PGM_DENSITY_SIGMAT_V

  ! =========================================================================
  ! 4. PDOK 4: KEDALAMAN DARI TEKANAN & LINTANG
  ! =========================================================================
  SUBROUTINE PGM_DEPTH_CALCULATOR()
    IMPLICIT NONE
    INTEGER :: i, N
    REAL, ALLOCATABLE :: P(:), LAT(:)
    REAL :: depth, gravity, x_sin2
    REAL, PARAMETER :: DEG_TO_RAD = 0.017453292519943295

    PRINT *, 'PROGRAM PERHITUNGAN KEDALAMAN DARI TEKANAN (PDOK No. 4)'
    PRINT *, 'Masukkan jumlah data N:'; READ *, N
    ALLOCATE(P(N), LAT(N))

    CALL INPUT_DATA('TEKANAN (dbar)', N, P)
    CALL INPUT_DATA('LINTANG (derajat)', N, LAT)

    PRINT *, '==============================================================='
    PRINT *, ' No   P(dbar)   Latitude(deg)   Gravity(m/s2)   Depth(m)'
    PRINT *, '---------------------------------------------------------------'

    DO i = 1, N
      x_sin2 = SIN(LAT(i) * DEG_TO_RAD)**2
      gravity = 9.780318 * (1.0 + 5.2788E-3*x_sin2 + 2.36E-5*x_sin2**2) + &
                1.092E-6 * P(i)
      depth = (((-1.82E-15*P(i) + 2.279E-10)*P(i) - 2.2512E-5)*P(i) + &
                9.72659) * P(i) / gravity

      WRITE(*,'(I3, F10.2, F15.3, F16.6, F14.3)') i, P(i), LAT(i), gravity, depth
    END DO
    PRINT *, '==============================================================='
    DEALLOCATE(P, LAT)
  END SUBROUTINE PGM_DEPTH_CALCULATOR


  ! =========================================================================
  ! 5. UNESCO: SUHU TITIK BEKU AIR LAUT (FREEZING POINT)
  ! =========================================================================
  SUBROUTINE PGM_FREEZING_POINT()
    IMPLICIT NONE
    INTEGER :: N, i
    DOUBLE PRECISION, ALLOCATABLE :: S(:), P(:), TF(:)

    PRINT *, 'PROGRAM PERHITUNGAN SUHU TITIK BEKU AIR LAUT (UNESCO 44)'
    PRINT *, 'Masukkan jumlah data (N):'; READ *, N
    ALLOCATE(S(N), P(N), TF(N))

    CALL INPUT_DOUBLE_DATA('SALINITAS (PSU)', N, S)
    CALL INPUT_DOUBLE_DATA('TEKANAN (dbar)', N, P)

    DO i = 1, N
      IF (S(i) <= 0.0D0 .OR. S(i) > 40.0D0) THEN
         TF(i) = 9999.0D0
      ELSE
         TF(i) = FREEZE(S(i), P(i))
      END IF
    END DO

    PRINT *, '----------------------------------------------------------'
    PRINT *, '    No     S (PSU)      P (dbar)      Tf (deg C)'
    PRINT *, '----------------------------------------------------------'
    DO i = 1, N
      WRITE(*,'(I5, 3F12.5)') i, S(i), P(i), TF(i)
    END DO
    DEALLOCATE(S, P, TF)
  END SUBROUTINE PGM_FREEZING_POINT

  DOUBLE PRECISION FUNCTION FREEZE(S, P)
    IMPLICIT NONE
    DOUBLE PRECISION, INTENT(IN) :: S, P
    DOUBLE PRECISION :: S_SQRT
    DOUBLE PRECISION, PARAMETER :: a1 = -5.75D-02, a2 = 1.710D-03, a3 = -2.154D-04
    DOUBLE PRECISION, PARAMETER :: b1 = -7.53D-04, b2 = -3.02D-06
    S_SQRT = SQRT(S)
    FREEZE = (a1*S) + (a2*S*S_SQRT) + (a3*S*S) + (b1*P) + (b2*P*S)
  END FUNCTION FREEZE


  ! =========================================================================
  ! 6. UNESCO: PANAS SPESIFIK AIR LAUT (SPECIFIC HEAT, Cp)
  ! =========================================================================
  SUBROUTINE PGM_SPECIFIC_HEAT()
    IMPLICIT NONE
    INTEGER :: N, I
    REAL, ALLOCATABLE :: S(:), T(:), P(:), CP(:)

    PRINT *, 'PROGRAM PANAS SPESIFIK AIR LAUT (UNESCO 44)'
    PRINT *, 'Masukkan jumlah data (N):'; READ *, N
    ALLOCATE(S(N), T(N), P(N), CP(N))

    CALL INPUT_TRIPLE_DATA('S (psu), T (deg C), P (dbar)', N, S, T, P)

    DO I = 1, N
      CP(I) = CPSW(S(I), T(I), P(I))
    END DO

    PRINT *, '--------------------------------------------------------'
    PRINT *, ' No   S(psu)   T(C)   P(dbar)   Cp (J/kg.C)'
    PRINT *, '--------------------------------------------------------'
    DO I = 1, N
      WRITE(*,'(I3,3F8.3,F14.4)') I, S(I), T(I), P(I), CP(I)
    END DO
    DEALLOCATE(S, T, P, CP)
  END SUBROUTINE PGM_SPECIFIC_HEAT

  REAL FUNCTION CPSW(S, T, P)
    IMPLICIT NONE
    REAL, INTENT(IN) :: S, T, P
    REAL :: SR, A, B, C, X, CPO, CPI, CP2
    SR = SQRT(ABS(S))
    A = (-1.38385E-3*T + 0.1072763)*T - 7.64357
    B = (5.148E-5*T - 0.07182)*T + 0.1770383
    C = ((2.093E-5*T - 2.65438E-3)*T + 0.1412855)*T
    X = 3.720283*SR + 21.0
    CPO = X + B*SR + A*S + C
    A = ((1.716E-8*T + 2.035E-6)*T - 3.13885E-4)*T + 1.45742E-2
    B = -0.49592
    C = ((2.2956E-11*T - 4.002E-9)*T + 2.87353E-7)*T - 1.08465E-5
    X = -2.3931E-4
    CPI = ((C*P + B)*P + A)*P + X
    A = (((-2.9179E-10*T + 2.594E-8)*T + 9.802E-7)*T - 1.2831E-5)*T + 4.324E-4
    B = (3.122E-8*T + 1.517E-6)*T - 1.2331E-4
    B = B + (-1.8448E-12*T + 2.3905E-9)*T + 1.17054E-7 - 2.9558E-6 + 9.9712E-8*T*SR
    C = (3.513E-12*T + 1.7682E-11)*T + 5.540E-10 - 1.4300E-12*T*SR
    CP2 = ((C*P + B)*P + A)*P * S
    CPSW = CPO + CPI + CP2
  END FUNCTION CPSW


  ! =========================================================================
! 7. UNESCO: LAJU PENURUNAN ADIABATIK SUHU (ATG)
! =========================================================================
SUBROUTINE PGM_ADIABATIC_LAPSE_RATE()
  IMPLICIT NONE
  INTEGER :: N, I
  REAL, ALLOCATABLE :: S(:), T(:), P(:), ATG(:)

  ! *** KOREKSI: Deklarasi REAL ATG_FUN dihapus dari sini ***

  PRINT *, 'PROGRAM LAJU PENURUNAN ADIABATIK SUHU (UNESCO 44)'
  PRINT *, 'Masukkan jumlah data (N):'; READ *, N
  ALLOCATE(S(N), T(N), P(N), ATG(N))

  CALL INPUT_TRIPLE_DATA('S (psu), T (deg C), P (dbar)', N, S, T, P)
  
  DO I = 1, N
    ATG(I) = ATG_FUN(S(I), T(I), P(I))
  END DO

  PRINT *, '--------------------------------------------------------'
  PRINT *, ' No    S(psu)   T(C)   P(dbar)   ATG (C/dbar)'
  PRINT *, '--------------------------------------------------------'
  DO I = 1, N
    WRITE(*,'(I3,3F8.3,F12.5)') I, S(I), T(I), P(I), ATG(I)
  END DO
  DEALLOCATE(S, T, P, ATG)
END SUBROUTINE PGM_ADIABATIC_LAPSE_RATE

REAL FUNCTION ATG_FUN(S, T, P)
  IMPLICIT NONE
  REAL, INTENT(IN) :: S, T, P
  REAL :: A
  A = 1.0 + 0.05*(S - 35.0)/35.0
  ATG_FUN = A * (1.5E-4 + 1.0E-7*P)
END FUNCTION ATG_FUN


! =========================================================================
! 8. UNESCO: SUHU POTENSIAL (POTENTIAL TEMPERATURE)
! =========================================================================
SUBROUTINE PGM_POTENTIAL_TEMPERATURE()
  IMPLICIT NONE
  INTEGER :: N, I
  REAL, ALLOCATABLE :: S(:), T(:), P(:), THETA(:)

  ! *** KOREKSI: Deklarasi REAL POT_TEMP/ATG_FUN dihapus dari sini ***

  PRINT *, 'PROGRAM SUHU POTENSIAL (UNESCO 44)'
  PRINT *, 'Masukkan jumlah data (N):'; READ *, N
  ALLOCATE(S(N), T(N), P(N), THETA(N))

  CALL INPUT_TRIPLE_DATA('S (psu), T (deg C), P (dbar)', N, S, T, P)
  
  DO I = 1, N
    THETA(I) = POT_TEMP(S(I), T(I), P(I))
  END DO

  PRINT *, '--------------------------------------------------------'
  PRINT *, ' No    S(psu)   T(C)   P(dbar)   Theta (deg C)'
  PRINT *, '--------------------------------------------------------'
  DO I = 1, N
    WRITE(*,'(I3,3F8.3,F14.5)') I, S(I), T(I), P(I), THETA(I)
  END DO
  DEALLOCATE(S, T, P, THETA)
END SUBROUTINE PGM_POTENTIAL_TEMPERATURE

REAL FUNCTION POT_TEMP(S, T, P)
  IMPLICIT NONE
  REAL, INTENT(IN) :: S, T, P
  REAL :: ATG, DP
  INTEGER :: K, NSTEPS

  ! *** KOREKSI: HAPUS 'REAL ATG_FUN' DI SINI agar linker tidak bingung ***
  
  NSTEPS = 100
  DP = P / REAL(NSTEPS)
  POT_TEMP = T
  DO K = 1, NSTEPS
    ATG = ATG_FUN(S, POT_TEMP, (K-0.5)*DP)
    POT_TEMP = POT_TEMP - ATG * DP
  END DO
END FUNCTION POT_TEMP


  ! =========================================================================
  ! 9. UNESCO: KECEPATAN SUARA DI AIR LAUT (SOUND SPEED)
  ! =========================================================================
  SUBROUTINE PGM_SOUND_SPEED()
  IMPLICIT NONE
  INTEGER :: N, i
  REAL, ALLOCATABLE :: S(:), T(:), P(:), C(:)
  
  ! *** Deklarasi fungsi SOUND_SPEED dihapus dari sini ***
  
  PRINT *, 'PROGRAM KECEPATAN SUARA DI AIR LAUT (SOUND SPEED)'
  PRINT *, 'Masukkan jumlah data N:'; READ *, N
  ALLOCATE(S(N), T(N), P(N), C(N))

  CALL INPUT_TRIPLE_DATA('S (psu), T (degC), P (dbar)', N, S, T, P)

  DO i = 1, N
    C(i) = SOUND_SPEED(S(i), T(i), P(i))
  END DO
  ! ...

    PRINT *, '--------------------------------------------------------'
    PRINT *, ' No   S(psu)   T(C)   P(dbar)   Sound Speed (m/s)'
    PRINT *, '--------------------------------------------------------'
    DO I = 1, N
      WRITE(*,'(I3,3F8.3,F14.4)') I, S(I), T(I), P(I), C(I)
    END DO
    DEALLOCATE(S, T, P, C)
  END SUBROUTINE PGM_SOUND_SPEED

  REAL FUNCTION SOUND_SPEED(S, T, P)
    IMPLICIT NONE
    REAL, INTENT(IN) :: S, T, P
    REAL :: T2, T3, T4, C0, C1, C2
    T2 = T*T; T3 = T2*T; T4 = T3*T
    C0 = 1402.388 + 5.03830*T - 5.81090E-2*T2 + 3.3432E-4*T3 - 1.47797E-6*T4
    C1 = (1.340*(S - 35.0)) + (1.630E-2*(S - 35.0)*T) + (1.675E-7*(S - 35.0)*T2)
    C2 = 0.0163 * P
    SOUND_SPEED = C0 + C1 + C2
  END FUNCTION SOUND_SPEED


! =========================================================================
! SUBROUTINES DAN FUNGSI BANTUAN (AUXILIARY)
! =========================================================================

! Subroutine untuk input data tunggal (untuk Program 1, 4, 5)
SUBROUTINE INPUT_DATA(prompt, N, arr)
  IMPLICIT NONE
  CHARACTER(*), INTENT(IN) :: prompt
  INTEGER, INTENT(IN) :: N
  REAL, INTENT(OUT) :: arr(:)
  INTEGER :: i
  
  PRINT *, 'Masukkan ', TRIM(prompt), ':'
  DO i = 1, N
    PRINT *, 'Data ke-', i
    READ *, arr(i)
  END DO
END SUBROUTINE INPUT_DATA

! Subroutine untuk input 3 data sekaligus (REAL/Single Precision)
SUBROUTINE INPUT_TRIPLE_DATA(prompt, N, S_arr, T_arr, P_arr)
  IMPLICIT NONE
  CHARACTER(*), INTENT(IN) :: prompt
  INTEGER, INTENT(IN) :: N
  REAL, INTENT(OUT) :: S_arr(:), T_arr(:), P_arr(:) ! Dideklarasikan sebagai REAL (REAL(4))
  INTEGER :: i
  
  PRINT *, 'Masukkan data ', TRIM(prompt), ' (S T P):'
  DO i = 1, N
    PRINT *, 'Data ke-', i, ':'
    READ *, S_arr(i), T_arr(i), P_arr(i)
  END DO
END SUBROUTINE INPUT_TRIPLE_DATA

! Subroutine untuk input double precision
SUBROUTINE INPUT_DOUBLE_DATA(prompt, N, arr)
  IMPLICIT NONE
  CHARACTER(*), INTENT(IN) :: prompt
  INTEGER, INTENT(IN) :: N
  DOUBLE PRECISION, INTENT(OUT) :: arr(:)
  INTEGER :: i
  
  PRINT *, 'Masukkan ', TRIM(prompt), ':'
  DO i = 1, N
    PRINT *, 'Data ke-', i
    READ *, arr(i)
  END DO
END SUBROUTINE INPUT_DOUBLE_DATA

END PROGRAM EOS80_INTEGRATOR