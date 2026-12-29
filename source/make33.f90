subroutine make33(MF)
!
!-----------------------------------------------------------------------------------------------------------------------------------
! Purpose   : Make MF33 and MF40
!
! Author    : Arjan Koning
!
! 2021-12-30: Original code
! 2026-11-29: Use the same fast-range energy map for LB=5 and LB=6.
!-----------------------------------------------------------------------------------------------------------------------------------
!
  use A0_tefal_mod
  implicit none
!
! Local data. A fast-range boundary with index a >= 2 labels the
! interval ending at that boundary, as in the original implementation.
! Ikeep gives the corresponding index on the original TASMAN grid.
! Akeep is the common zero/one mask for that observable in all blocks.
!
  integer, intent(in) :: MF
  logical :: flag33(nummt)
  logical :: selected(numchan)
  logical :: Akeep(numchan,0:numencov+1)
  integer :: Ikeep(numchan,0:numencov+1), Nkeep(numchan)
  integer :: N33adopt(numchan), N8adopt(numchan)
  integer :: covstep, i, j, a, b, i1, i2, ib, ichan, ichan2
  integer :: iE, iE5, iE5b, iE8, iEb, iza, MT, MT2, Nsec, nen
  integer :: Nthresh(nummt), NthZA, ires, nfast
  integer :: N33read, N8read
  real(sgl) :: E33end(numchan), Egrid(0:numencov+1)
  real(sgl) :: Efast(numchan,0:numencov+1)
  real(sgl) :: ELB5(0:numencov+1), ELB8(0:numencov+1), EZA(0:numencov+1)
  real(sgl) :: Eprev
  real(dbl) :: err, val
  real(sgl), parameter :: Efirst = 1.e-11_sgl ! 1.e-5 eV
  real(dbl), allocatable :: RZA(:,:,:), Rmt8(:,:), Rmtfinal(:,:,:)
!
! ***************************** Make MF33 ******************************
!
  covstep = 2
  Emincov = 0.
  if (flaggpf .and. k0 == 1) then
    if (NER > 0) then
      if (LRU(NER) > 0) Emincov = EHres * 1.e-6
    endif
  endif
  if (Nencov < 2 .or. Nencov > numencov) then
    write(*,*) ' TEFAL-error: Invalid covariance energy grid size', Nencov
    stop 1
  endif
!
! Preserve the original TASMAN grid. Retain the original convention of
! moving the first point above the resonance boundary to that boundary,
! but do not modify Ecov, and retain an exact boundary if already present.
!
  Egrid = Ecov
  Egrid(1) = Efirst
  ires = 0
  if (Emincov > Egrid(1) .and. Emincov <= Egrid(Nencov)) then
    do i = 2, Nencov
      if (Egrid(i) >= Emincov) then
        Egrid(i) = Emincov
        ires = i
        exit
      endif
    enddo
  endif
!
! Use one threshold index per MT for both axes of every covariance block.
!
  Nthresh = 0
  do MT = 1, nummt
    if (.not. mtexist(MF-30,MT)) cycle
    do i = 2, Nencov
      if (Egrid(i-1) < EthMT(MT) .and. Egrid(i) >= EthMT(MT)) then
        Nthresh(MT) = i
        exit
      endif
    enddo
  enddo
!
! Initialization of the ENDF arrays (as in the original routine).
!
  NL33read = 0
  NC33read = 0
  NI33read = 0
  NT33read = 0
  NE33read = 0
  LB8read = 0
  NE8read = 0
  NT8read = 0
  MT33read = 0
  MTLread = 0
  MAT1read = 0
  LSread = 0
  LBread = 0
  b33read = 0.
  b33MTread = 0.
  b8read = 0.
  XMF1read = 0.
  XLFS1read = 0.
  b33 = 0.
  b33MT = 0.
  b8 = 0.
  b33ZA = 0.
  flag33 = .false.
  selected = .false.
  Ikeep = 0
  Nkeep = 0
  Akeep = .false.
  Efast = 0.
  N33adopt = 0
  N8adopt = 0
  E33end = 0.
  allocate(Rmt8(Nchancov,numencov+1))
  allocate(Rmtfinal(Nchancov,numencov+1,numencov+1))
  allocate(RZA(Ncovrp,Nencov,Nencov))
  Rmt8 = 0.
  Rmtfinal = 0.
  RZA = 0.
!
! Determine the channels to be written. Use the same selection for
! diagonal and cross-reaction blocks. Read adopted diagonal data before
! building the fast-range maps so either axis knows the adopted endpoint.
!
  do MT = 1, nummt
    if (.not. mtexist(MF-30,MT)) cycle
    if (MF == 40) then
      if (.not. mtexist(10,MT)) cycle
      if (MT <= 3 .or. (MT >= 51 .and. MT <= 91) .or. MT >= 201) cycle
      if (MT == 5 .and. flagcovrp .and. Ncovrp > 0) cycle
    endif
    if (MT >= 51 .and. MT <= 91 .and. covdiscrete == 0) cycle
    if (MT >= 51 .and. MT <= 90 .and. MT > 50+covdiscrete) cycle
    if (MT >= 600 .and. .not. flagparcov) cycle
    do ichan = 1, Nchancov
      if (MT /= MTindex(ichan)) cycle
      if (MF == 33 .and. MTindexiso(ichan) /= -1) cycle
      selected(ichan) = .true.
      if (adopt(MF,MT) .and. MTindexiso(ichan) == -1) then
        call read33(MT)
        N33read = NE33read(ichan,1)
        N8read = NE8read(ichan)
        if (N33read < 2 .or. N33read > numencov+1 .or. N8read < 0 .or. N8read > numencov+1) then
          write(*,*) ' TEFAL-error: Invalid adopted covariance grid for MT', MT
          stop 1
        endif
        N33adopt(ichan) = N33read
        N8adopt(ichan) = N8read
        E33end(ichan) = b33MTread(ichan,N33read)*1.e-6
      endif
    enddo
  enddo
!
! Build one reusable fast-range grid for each channel. Entry 1 is only
! a boundary; entries 2:Nkeep are mapped covariance intervals.
! If adopted covariance data exist, the fast grid starts at the end of
! the adopted LB=5 range. No cross-covariance is invented for that prefix.
!
  do ichan = 1, Nchancov
    if (.not. selected(ichan)) cycle
    MT = MTindex(ichan)
    Nkeep(ichan) = 1
    Efast(ichan,1) = Efirst
    if (N33adopt(ichan) > 0) Efast(ichan,1) = E33end(ichan)
    do i = 2, Nencov
      if (Egrid(i) < EthMT(MT)) cycle
      if (Egrid(i) <= 1.001*E33end(ichan)) cycle
      if (Egrid(i) > Eswitch .and. (MT >= 6 .or. MT == 4) .and. MT /= 18) cycle
      if (i /= Nthresh(MT) .and. i /= ires .and. mod(i,covstep) == 1 .and. i /= Nencov) cycle
      val = Egrid(i)
      if (i == Nthresh(MT)) val = EthMT(MT)
      a = Nkeep(ichan) + 1
      if (val <= Efast(ichan,a-1)) cycle
      Nkeep(ichan) = a
      Efast(ichan,a) = val
      Ikeep(ichan,a) = i
!
! The interval ending at the reaction threshold is below threshold.
! Use the same mask on the LB=5 diagonal block and on both LB=6 axes.
! Likewise preserve the original MF32 resonance suppression, but make
! it a common per-interval operation rather than a pair-specific edit.
!
      Akeep(ichan,a) = .true.
      if (val <= EthMT(MT)) Akeep(ichan,a) = .false.
      if (adopt(32,151) .and. Efast(ichan,a)*1.e6_sgl <= EHres) Akeep(ichan,a) = .false.
    enddo
  enddo
!
! *********************** Construct ENDF blocks ************************
!
  do MT = 1, nummt
    if (.not. mtexist(MF-30,MT)) cycle
    if (MF == 40) then
      if (.not. mtexist(10,MT)) cycle
      if (MT <= 3 .or. (MT >= 51 .and. MT <= 91) .or. MT >= 201) cycle
!
! ********** Covariances for residual production cross sections ********
! Keep the original MF40/MT5 convention, but use a consistent index map
! for both axes and do not mutate the source energy grid.
!
      if (MT == 5 .and. flagcovrp .and. Ncovrp > 0) then
        do iza = 1, Ncovrp
          NthZA = 0
          do i = 2, Nencov
            if (Egrid(i-1) < EthZA(iza) .and. Egrid(i) >= EthZA(iza)) then
              NthZA = i
              exit
            endif
          enddo
          iE = 1
          EZA(1) = Efirst
          do i = 2, Nencov
            if (Egrid(i) < EthZA(iza)) cycle
            if (i /= NthZA .and. i /= ires .and. mod(i,covstep) == 1 .and. i /= Nencov) cycle
            val = Egrid(i)
            if (i == NthZA) val = EthZA(iza)
            if (val <= EZA(iE)) cycle
            iE = iE + 1
            EZA(iE) = val
            iEb = iE-1
            Eprev = EZA(iE-1)
            do j = i, Nencov
              if (Egrid(j) < EthZA(iza)) cycle
              if (j /= NthZA .and. j /= ires .and. mod(j,covstep) == 1 .and. j /= Nencov) cycle
              val = Egrid(j)
              if (j == NthZA) val = EthZA(iza)
              if (val <= Eprev) cycle
              Eprev = val
              iEb = iEb + 1
              RZA(iza,iE,iEb) = Rrp(iza,i,j)
            enddo
          enddo
          if (iE < 2) then
            write(*,*) ' TEFAL-error: Empty residual covariance grid', iza
            stop 1
          endif
          NE33ZA(iza,1) = iE
          do iE = 1, NE33ZA(iza,1)
            b33ZA(iza,iE) = EZA(iE)*1.e6
          enddo
          b33ZA(iza,1) = 1.e-5
          ib = NE33ZA(iza,1)
          do iE = 2, NE33ZA(iza,1)
            do iEb = iE, NE33ZA(iza,1)
              ib = ib+1
              b33ZA(iza,ib) = RZA(iza,iE,iEb)
            enddo
          enddo
          MT33ZA(iza,1) = 5
          NC33ZA(iza,1) = 0
          NT33ZA(iza,1) = ib
          NI33ZA(iza,1) = 1
          MAT1ZA(iza,1) = 0
          LSZA(iza,1) = 1
          LBZA(iza,1) = 5
        enddo
        flag33(MT) = .true.
        NL33(MF,MT) = 1
        goto 400
      endif
    endif
!
! ********** Covariances for all other channels ************************
!
    do ichan = 1, Nchancov
      if (.not. selected(ichan) .or. MT /= MTindex(ichan)) cycle
      nfast = Nkeep(ichan)
      N33read = N33adopt(ichan)
      N8read = N8adopt(ichan)
      if (nfast < 2 .and. N33read == 0) cycle
      ELB5 = 0.
      ELB8 = 0.
!
! Adopted LB=5 prefix, if present. The adopted and calculated parts
! are independent, as in the original TEFAL implementation.
!
      if (N33read > 0) then
        do iE5 = 1, N33read
          ELB5(iE5) = b33MTread(ichan,iE5)*1.e-6
        enddo
        ib = N33read
        do iE5 = 2, N33read
          do iE5b = iE5, N33read
            ib = ib+1
            Rmtfinal(ichan,iE5,iE5b) = b33MTread(ichan,ib)
          enddo
        enddo
        iE5 = N33read
      else
        ELB5(1) = Efast(ichan,1)
        iE5 = 1
      endif
      if (N8read > 0) then
        do iE8 = 1, N8read
          ELB8(iE8) = b8read(ichan,2*iE8-1)*1.e-6
          Rmt8(ichan,iE8) = b8read(ichan,2*iE8)
        enddo
        iE8 = N8read
      else
        ELB8(1) = Efast(ichan,1)
        iE8 = 1
      endif
      if (iE5+nfast-1 > ubound(ELB5,1) .or. iE8+nfast-1 > ubound(ELB8,1)) then
        write(*,*) ' TEFAL-error: Increase covariance grid capacity for MT', MT
        stop 1
      endif
!
! Append the selected fast-range boundaries and LB=8 variances.
! Preserve the existing short-range variance prescription.
!
      do a = 2, nfast
        i = Ikeep(ichan,a)
        iE5 = iE5+1
        ELB5(iE5) = Efast(ichan,a)
        if (Efast(ichan,a) <= ELB8(iE8)) cycle
        iE8 = iE8+1
        ELB8(iE8) = Efast(ichan,a)
        if (flageaf) then
          err = relerr(ichan,i)**2
          Rmt8(ichan,iE8) = err
        else
          err = (xserr(ichan,i)*1.e-3)**2
          Rmt8(ichan,iE8) = 1.e-3*err
          if (i == 2 .and. N8read == 0) then
            err = (xserr(ichan,1)*1.e-3)**2
            Rmt8(ichan,1) = 1.e-3*err
          endif
        endif
      enddo
      NE33(ichan,1) = iE5
      NE33(ichan,2) = nfast
      NE8(ichan) = iE8
!
! Intra-MT covariance: use the same selected indices and mask as LB=6.
!
      nen = max(1,N33read)-1
      do a = 2, nfast
        i = Ikeep(ichan,a)
        do b = a, nfast
          j = Ikeep(ichan,b)
          val = 0.
          if (Akeep(ichan,a) .and. Akeep(ichan,b)) val = Rmt(ichan,i,j)
          Rmtfinal(ichan,nen+a,nen+b) = val
        enddo
      enddo
!
! *********************** Covariances in ENDF format *******************
!
      do iE5 = 1, NE33(ichan,1)
        b33MT(ichan,iE5) = ELB5(iE5)*1.e6
      enddo
      if (N33read == 0) b33MT(ichan,1) = 1.e-5
      do iE8 = 1, NE8(ichan)
        b8(ichan,2*iE8-1) = ELB8(iE8)*1.e6
        b8(ichan,2*iE8) = max(Rmt8(ichan,iE8),1.e-20)
        if (adopt(32,151) .and. b8(ichan,2*iE8-1) <= EHres) b8(ichan,2*iE8) = 0.
      enddo
      b8(ichan,2*NE8(ichan)) = 0.
      ib = NE33(ichan,1)
      if (.not. flageaf) then
        do iE5 = 2, NE33(ichan,1)
          do iE5b = iE5, NE33(ichan,1)
            ib = ib+1
            b33MT(ichan,ib) = Rmtfinal(ichan,iE5,iE5b)
            if (adopt(32,151) .and. (b33MT(ichan,iE5) <= EHres .or. b33MT(ichan,iE5b) <= EHres)) &
 &            b33MT(ichan,ib) = 0.
          enddo
        enddo
      endif
!
! ENDF parameters.
!
      if (MF == 33) then
        flag33(MT) = .true.
      else
        if (MTindexiso(ichan) /= -1) flag33(MT) = .true.
        if (Nisocov(MT) /= NSt(MT)) flag33(MT) = .false.
        if (MT == 18 .and. mtexist(10,18)) flag33(18) = .true.
      endif
      MT33(ichan,1) = MTindex(ichan)
      NC33(ichan,1) = 0
      NT33(ichan,1) = (NE33(ichan,1)*(NE33(ichan,1)+1))/2
      NI33(ichan,1) = 1
      XMF1(ichan,1) = 0.
      if (flagsubfis .and. MT == 18) XMF1(ichan,1) = 10
      if (MF == 40) XMF1(ichan,1) = 10
      XLFS1(ichan,1) = 0.
      if (flageaf) then
        LB8 = 1
      else if (MF == 33) then
        NI33(ichan,1) = 2
        LB8 = 8
      endif
      MAT1(ichan,1) = 0
      IZAP1(ichan,1) = 0
      LS(ichan,1) = 1
      LB(ichan,1) = 5
      NT8(ichan) = 2*NE8(ichan)
!
! Inter-MT covariances. The grids and index maps are identical to the
! fast-range portion of the corresponding LB=5 blocks. TASMAN stores
! only the upper triangle in channel order, not necessarily MT order.
!
      Nsec = 1
      if (MF == 33 .and. flagMTint(ichan) .and. nfast >= 2 .and. .not. flageaf) then
        i1 = MTintindex(ichan)
        do MT2 = MT+1, nummt
          do ichan2 = 1, Nchancov
            if (MT2 /= MTindex(ichan2) .or. .not. selected(ichan2)) cycle
            if (.not. flagMTint(ichan2) .or. Nkeep(ichan2) < 2) cycle
            if (flagsubfis .and. MT2 == 18) cycle
            i2 = MTintindex(ichan2)
            Nsec = Nsec+1
            NE33(ichan,Nsec) = nfast
            if (1+nfast*Nkeep(ichan2) > size(b33,3)) then
              write(*,*) ' TEFAL-error: LB=6 covariance storage too small', MT, MT2
              stop 1
            endif
            do a = 1, nfast
              b33(i1,Nsec,a) = Efast(ichan,a)*1.e6
            enddo
            if (N33adopt(ichan) == 0) b33(i1,Nsec,1) = 1.e-5
            ib = nfast
            do b = 1, Nkeep(ichan2)
              ib = ib+1
              b33(i1,Nsec,ib) = Efast(ichan2,b)*1.e6
            enddo
            if (N33adopt(ichan2) == 0) b33(i1,Nsec,nfast+1) = 1.e-5
            do a = 2, nfast
              i = Ikeep(ichan,a)
              do b = 2, Nkeep(ichan2)
                j = Ikeep(ichan2,b)
                ib = ib+1
                val = 0.
                if (Akeep(ichan,a) .and. Akeep(ichan2,b)) then
                  if (i1 <= i2) then
                    val = Rcov(i1,i,i2,j)
                  else
                    val = Rcov(i2,j,i1,i)
                  endif
                endif
                b33(i1,Nsec,ib) = val
              enddo
            enddo
            MT33(ichan,Nsec) = MTindex(ichan2)
            NC33(ichan,Nsec) = 0
            NT33(ichan,Nsec) = ib
            NI33(ichan,Nsec) = 1
            MAT1(ichan,Nsec) = 0
            IZAP1(ichan,Nsec) = 1000*Ztarget+Atarget
            XMF1(ichan,Nsec) = 0.
            XLFS1(ichan,Nsec) = 0.
            LS(ichan,Nsec) = 0
            LB(ichan,Nsec) = 6
          enddo
        enddo
      endif
      NL33(MF,MT) = Nsec
      MTL(MT) = 0
    enddo
  400 if (flag33(MT)) then
      mtexist(MF,MT) = .true.
      mfexist(MF) = .true.
    endif
  enddo
  deallocate(Rmt8,Rmtfinal,RZA)
  return
end subroutine make33
! Copyright A.J. Koning 2021
