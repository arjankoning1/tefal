module A1_capture_primary_mod
! Capture-exclusive photons from TALYS (version 1 primary sidecar).
! The old TEFAL photon path is untouched unless captureprimary y is requested.
  use A0_tefal_mod, only: sgl,dbl,k0,Ztarget,Atarget,flagblock,flagendfdet,flaggpf, &
 & flaggam13,flaggamspec,adopt,numcut,eninc,idnum,idchannel,xsexcl,xsgamexcl, &
 & ZA,AWR,MAT,NP,E3,NK,mfexist,mtexist,blank2,SEND,Ltarget
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: flagcaptureprimary,capture_prepare,capture_write6,capture_write12,capture_write15
  logical :: flagcaptureprimary=.false.
  real(dbl), parameter :: gridtol=2.d-6, xstol=3.d-5, closuretol=0.05d0, weakbalancetol=2.d-4
  type :: line_type
    integer :: parent=0, daughter=0 ! parent=-1 for primary
    real(dbl) :: e=0.d0, es=0.d0, xs=0.d0
  end type
  type :: point_type
    real(dbl) :: e=0.d0, cap=0.d0, gam=0.d0, source_e=0.d0, weight=0.d0, yc=0.d0
    logical :: haspri=.false.,hasgam=.false.,hasspec=.false.,available=.false.
    type(line_type), allocatable :: lines(:)
    real(dbl), allocatable :: edge(:),density(:) ! MeV, normalized per MeV; histogram, terminal value 0
  end type
  type(point_type), allocatable :: pt(:)
  type(line_type), allocatable :: catalog(:)
  real(dbl), allocatable :: yields(:,:),total(:)
  integer, allocatable :: outindex(:)
  real(sgl), allocatable :: outenergy(:)
  logical :: ready=.false.,hascontinuum=.false.
  character(len=11), external :: endf
contains
  subroutine fail(message)
    character(len=*),intent(in) :: message
    write(*,'(a)') ' TEFAL-error (captureprimary): '//trim(message)
    error stop 1
  end subroutine

  logical function same_energy(a,b)
    real(dbl),intent(in)::a,b
    same_energy=abs(a-b)<=gridtol*max(abs(a),abs(b),1.d-30)
  end function

  integer function point_index(e) result(i)
    real(dbl),intent(in)::e
    integer :: j
    i=0
    do j=1,size(pt)
      if (.not.same_energy(e,pt(j)%e)) cycle
      if (i/=0) call fail('ambiguous incident energy in TALYS grid')
      i=j
    enddo
  end function

  subroutine check_read(ios,what)
    integer,intent(in)::ios
    character(len=*),intent(in)::what
    if (ios/=0) call fail('cannot read '//what)
  end subroutine

  subroutine read_primary_file(idc)
    integer,intent(in)::idc
    integer :: u,ios,z,a,mode,i,j,n,lev
    character(len=512)::s
    real(dbl)::e,cap,gam,source_e,w,e0,eg,x,y,ps
    logical::available,constrained
    type(line_type),allocatable::ls(:)
    open(newunit=u,file='xs000000.pri',status='old',action='read',iostat=ios)
    call check_read(ios,'xs000000.pri (run revised TALYS with egaf > 0)')
    read(u,'(a)',iostat=ios)s
    call check_read(ios,'primary version header')
    if(trim(s)/='# TALYS_CAPTURE_PRIMARY 1') call fail('unsupported primary sidecar version')
    read(u,'(a)',iostat=ios)s
    call check_read(ios,'primary target header')
    if(index(s,'# target_Z target_A egafmodel:')/=1) call fail('invalid primary target header')
    read(s(index(s,':')+1:),*,iostat=ios)z,a,mode
    call check_read(ios,'primary target identifiers')
    if(z/=Ztarget.or.a/=Atarget.or.mode<1.or.mode>3) call fail('wrong target or EGAF mode in sidecar')
    do
      read(u,'(a)',iostat=ios)s
      if(ios<0)exit
      call check_read(ios,'primary block header')
      if(len_trim(s)==0)cycle
      if(trim(s)/='# incident')then
        if(s(1:1)=='#')cycle
        call fail('unexpected primary record')
      endif
      read(u,*,iostat=ios)e,n,cap,gam,source_e,w,available
      call check_read(ios,'primary incident record')
      if(.not.all(ieee_is_finite([e,cap,gam,source_e,w]))) call fail('nonfinite primary metadata')
      if(e<=0.d0.or.cap<0.d0.or.gam<0.d0.or.source_e<=0.d0.or.w<0.d0.or.w>1.d0.or.n<0) &
 &      call fail('invalid primary metadata')
      if(n>100000)call fail('implausible number of primary lines')
      if(.not.available.and.n/=0)call fail('unavailable primary block has lines')
      i=point_index(e)
      allocate(ls(n))
      ps=0.d0
      do j=1,n
        read(u,*,iostat=ios)lev,e0,eg,x,y,constrained
        call check_read(ios,'primary line')
        if(.not.all(ieee_is_finite([e0,eg,x,y])))call fail('nonfinite primary line')
        if(lev<0.or.e0<=0.d0.or.eg<e0.or.x<0.d0.or.y<0.d0.or.cap<=0.d0) call fail('invalid primary line')
        if(abs(x-y*cap)>xstol*max(x,1.d-30)) call fail('inconsistent primary multiplicity')
        if(any(ls(1:j-1)%daughter==lev))call fail('duplicate primary level')
        ls(j)=line_type(-1,lev,e0,0.d0,x)
        ps=ps+x
      enddo
      if(ps>cap*(1.d0+xstol).or.ps>gam*(1.d0+xstol))call fail('primary sum exceeds capture or gamma total')
      if(i/=0)then
        if(pt(i)%haspri)call fail('duplicate primary incident block')
        if(abs(cap-real(xsexcl(idc,i),dbl))>xstol*max(cap,abs(real(xsexcl(idc,i),dbl)),1.d-30)) &
 &        call fail('primary capture cross section disagrees with xs000000.tot')
        if(abs(gam-real(xsgamexcl(idc,i),dbl))>xstol*max(gam,abs(real(xsgamexcl(idc,i),dbl)),1.d-30)) &
 &        call fail('primary photon total disagrees with xs000000.tot')
        pt(i)%cap=cap;pt(i)%gam=gam;pt(i)%source_e=source_e;pt(i)%weight=w
        pt(i)%haspri=.true.;pt(i)%available=available
        call move_alloc(ls,pt(i)%lines)
        if(cap<=0.d0.and.gam>0.d0)call fail('photons without capture cross section')
      else
        deallocate(ls)
      endif
    enddo
    close(u)
    if(any(.not.pt%haspri))call fail('primary sidecar does not cover the TEFAL incident grid up to numcut')
  end subroutine

  subroutine header_value(s,key,value,found)
    character(len=*),intent(in)::s,key
    character(len=*),intent(out)::value
    logical,intent(out)::found
    integer::i,j
    found=.false.;value=''
    i=index(s,key)
    if(i==0)return
    j=index(s(i+len_trim(key):),':')
    if(j==0)return
    value=adjustl(s(i+len_trim(key)+j:));found=.true.
  end subroutine

  subroutine next_data(u,s,first)
    integer,intent(in)::u
    character(len=*),intent(out)::s
    logical,intent(in)::first
    integer::ios,nskip
    do nskip=1,16
      read(u,'(a)',iostat=ios)s
      call check_read(ios,'TALYS photon data row')
      s=adjustl(s)
      if(len_trim(s)>0)then
        if(s(1:1)>='0'.and.s(1:1)<='9')return
        if(s(1:1)=='+'.or.s(1:1)=='-'.or.s(1:1)=='.')then
          if(len_trim(s)>1)then
            if(s(2:2)>='0'.and.s(2:2)<='9')return
          endif
        endif
      endif
      if(.not.first.or.index(s,'E-incident [MeV]')>0.or.index(s,'entries:')>0) &
 &      call fail('unexpected header within TALYS photon data')
    enddo
    call fail('TALYS photon table has no numeric rows')
  end subroutine

  subroutine read_secondary_file
    integer::u,ios,i,j,n,ip,ifin
    real(dbl)::e,x,es,ef,eg
    logical::found
    character(len=512)::s,v
    type(line_type),allocatable::ls(:)
    open(newunit=u,file='xs000000.gam',status='old',action='read',iostat=ios)
    call check_read(ios,'xs000000.gam (TALYS endf y required)')
    e=-1.d0
    do
      read(u,'(a)',iostat=ios)s
      if(ios<0)exit
      call check_read(ios,'secondary header')
      call header_value(s,'E-incident [MeV]',v,found)
      if(found)then
        read(v,*,iostat=ios)e
        call check_read(ios,'secondary incident energy')
        cycle
      endif
      call header_value(s,'entries',v,found)
      if(.not.found)cycle
      read(v,*,iostat=ios)n
      call check_read(ios,'secondary line count')
      if(e<=0.d0.or.n<0.or.n>1000000)call fail('invalid secondary block')
      i=point_index(e)
      allocate(ls(n))
      do j=1,n
        call next_data(u,s,j==1)
        read(s,*,iostat=ios)ip,ifin,x,es,ef,eg
        call check_read(ios,'secondary gamma line')
        if(.not.all(ieee_is_finite([x,es,ef,eg])))call fail('nonfinite secondary gamma data')
        if(ip<=ifin.or.ifin<0.or.x<0.d0.or.eg<=0.d0.or.es<ef)call fail('invalid secondary gamma line')
        if(abs((es-ef)-eg)>3.d-6*max(es,1.d0))call fail('secondary energies inconsistent')
        if(any(ls(1:j-1)%parent==ip.and.ls(1:j-1)%daughter==ifin))call fail('duplicate secondary transition')
        ls(j)=line_type(ip,ifin,eg,es,x)
      enddo
      if(i/=0)then
        if(pt(i)%hasgam)call fail('duplicate secondary incident block')
        pt(i)%hasgam=.true.
        pt(i)%lines=[pt(i)%lines,ls]
      endif
      deallocate(ls)
      e=-1.d0
    enddo
    close(u)
    if(any(.not.pt%hasgam.and.pt%gam>0.d0))call fail('secondary file does not cover positive capture photon grid')
  end subroutine

  subroutine read_continuum_file
    integer::u,ios,i,j,n
    real(dbl)::e,row(8)
    real(dbl),allocatable::grid(:),dens(:)
    logical::found
    character(len=512)::s,v
    open(newunit=u,file='sp000000.tot',status='old',action='read',iostat=ios)
    call check_read(ios,'sp000000.tot (TALYS endf y, block y, spectra required)')
    e=-1.d0
    do
      read(u,'(a)',iostat=ios)s
      if(ios<0)exit
      call check_read(ios,'continuum header')
      call header_value(s,'E-incident [MeV]',v,found)
      if(found)then
        read(v,*,iostat=ios)e
        call check_read(ios,'continuum incident energy')
        cycle
      endif
      call header_value(s,'entries',v,found)
      if(.not.found)cycle
      read(v,*,iostat=ios)n
      call check_read(ios,'continuum grid size')
      if(e<=0.d0.or.n<2.or.n>1000000)call fail('invalid continuum block')
      i=point_index(e)
      allocate(grid(n),dens(n))
      do j=1,n
        call next_data(u,s,j==1)
        read(s,*,iostat=ios)row
        call check_read(ios,'exclusive spectrum row')
        if(.not.all(ieee_is_finite(row)))call fail('nonfinite continuum data')
        if(row(1)<0.d0.or.row(2)<0.d0)call fail('negative continuum energy or density')
        grid(j)=row(1);dens(j)=row(2)
        if(j>1)then
          if(grid(j)<=grid(j-1))call fail('continuum energy grid not strictly increasing')
        endif
      enddo
      if(i/=0)then
        if(pt(i)%hasspec)call fail('duplicate continuum incident block')
        allocate(pt(i)%edge(n+1),pt(i)%density(n+1))
        pt(i)%edge(1)=0.d0
        pt(i)%edge(2:n)=0.5d0*(grid(1:n-1)+grid(2:n))
        pt(i)%edge(n+1)=grid(n)+0.5d0*(grid(n)-grid(n-1))
        pt(i)%density(1:n)=dens;pt(i)%density(n+1)=0.d0
        pt(i)%hasspec=.true.
      endif
      deallocate(grid,dens)
      e=-1.d0
    enddo
    close(u)
  end subroutine

  subroutine complete_spectra
    integer::i,j,n,u,ios
    real(dbl)::remaining,ds,integ,scale,raw,moment,delta,ep
    open(newunit=u,file='captureprimary.diag',status='replace',action='write',iostat=ios)
    call check_read(ios,'captureprimary.diag')
    write(u,'(a)') '# E(MeV) source_E weight capture(mb) gamma(mb) primary(mb) secondary(mb) raw_cont(mb)'// &
 & ' desired_cont(mb) raw_minus_desired/total scale mean_gamma_energy_sum(MeV/capture)'
    do i=1,size(pt)
      if(pt(i)%gam<=0.d0)cycle
      if(.not.pt(i)%hasspec)then
        j=point_index(pt(i)%source_e)
        if(j==0)call fail('missing thermal source energy in primary grid')
        if(.not.pt(j)%hasspec.or.pt(j)%gam<=0.d0)then
          if(abs(pt(i)%gam-sum(pt(i)%lines%xs))<=xstol*pt(i)%gam)cycle
          call fail('missing continuum at indicated source energy')
        endif
        if(.not.(pt(i)%e<pt(j)%e))call fail('missing explicit continuum, not thermal extrapolation')
        pt(i)%edge=pt(j)%edge
        ! Source density may already have been normalized. Delay all normalization to second pass.
        pt(i)%density=pt(j)%density*pt(i)%gam/pt(j)%gam
        pt(i)%hasspec=.true.
      endif
    enddo
    do i=1,size(pt)
      ds=sum(pt(i)%lines%xs)
      remaining=pt(i)%gam-ds
      if(remaining < -xstol*max(pt(i)%gam,1.d-30))call fail('sum of primary and secondary photons exceeds photon total')
      remaining=max(0.d0,remaining)
      raw=0.d0
      if(pt(i)%hasspec)then
        n=size(pt(i)%edge)-1
        raw=sum((pt(i)%edge(2:n+1)-pt(i)%edge(1:n))*pt(i)%density(1:n))
      endif
      delta=(raw-remaining)/max(pt(i)%gam,1.d-30)
      if(abs(raw-remaining)>closuretol*max(pt(i)%gam,1.d-30))then
        write(*,'(a,3es16.7)') ' TEFAL: E, raw continuum, required continuum: ',pt(i)%e,raw,remaining
        call fail('photon balance exceeds 5% of gamma total; inspect missing or double-counted lines')
      endif
      ! Keep a measured weak continuum; omitted weak lines need not be assigned to it.
      if(remaining<=weakbalancetol*max(pt(i)%gam,1.d-30).and. &
 &      abs(raw-remaining)<=weakbalancetol*max(pt(i)%gam,1.d-30))remaining=raw
      scale=0.d0
      if(remaining>0.d0.and.raw<=0.d0)then
        if(remaining>xstol*max(pt(i)%gam,1.d-30))call fail('nonzero continuum yield but no continuum spectrum')
        remaining=0.d0 ! rounding only
      endif
      if(pt(i)%cap>0.d0)pt(i)%yc=remaining/pt(i)%cap
      if(raw>0.d0.and.remaining>0.d0)then
        scale=remaining/raw
        if(abs(scale-1.d0)>0.1d0)write(*,'(a,2es15.6)') &
 &        ' TEFAL-warning: continuum rescale at E [MeV], factor: ',pt(i)%e,scale
        pt(i)%density=pt(i)%density/raw ! unit integral for MF15
        hascontinuum=.true.
      else
        if(allocated(pt(i)%edge))deallocate(pt(i)%edge,pt(i)%density)
        allocate(pt(i)%edge(2),pt(i)%density(2))
        pt(i)%edge=[0.d0,1.d-6];pt(i)%density=[1.d6,0.d0] ! immaterial if continuum yield=0
      endif
      n=size(pt(i)%edge)-1
      integ=sum((pt(i)%edge(2:n+1)-pt(i)%edge(1:n))*pt(i)%density(1:n))
      if(abs(integ-1.d0)>1.d-10)call fail('internal continuum normalization error')
      moment=0.d0
      do j=1,size(pt(i)%lines)
        ep=pt(i)%lines(j)%e
        if(pt(i)%lines(j)%parent==-1)ep=ep+pt(i)%e*real(AWR,dbl)/(1.d0+real(AWR,dbl))
        moment=moment+ep*pt(i)%lines(j)%xs/max(pt(i)%cap,1.d-30)
      enddo
      moment=moment+pt(i)%yc*sum(0.5d0*(pt(i)%edge(2:n+1)**2-pt(i)%edge(1:n)**2)*pt(i)%density(1:n))
      write(u,'(12es19.10)') pt(i)%e,pt(i)%source_e,pt(i)%weight,pt(i)%cap,pt(i)%gam, &
 & sum(pt(i)%lines%xs,mask=pt(i)%lines%parent==-1),sum(pt(i)%lines%xs,mask=pt(i)%lines%parent/=-1), &
 & raw,remaining,delta,scale,moment
    enddo
    close(u)
  end subroutine

  integer function find_line(l)result(j)
    type(line_type),intent(in)::l
    integer::k
    j=0
    do k=1,size(catalog)
      if(catalog(k)%parent/=l%parent.or.catalog(k)%daughter/=l%daughter)cycle
      if(.not.same_energy(catalog(k)%e,l%e))call fail('energy changed for same discrete transition')
      j=k;return
    enddo
  end function

  subroutine build_catalog
    integer::i,j,k,n
    allocate(catalog(0))
    do i=1,size(pt)
      do j=1,size(pt(i)%lines)
        if(pt(i)%lines(j)%xs<=0.d0)cycle
        k=find_line(pt(i)%lines(j))
        if(k==0)catalog=[catalog,pt(i)%lines(j)]
      enddo
    enddo
    n=size(catalog)
    allocate(yields(n,size(pt)),total(size(pt)))
    yields=0.d0
    do i=1,size(pt)
      do j=1,size(pt(i)%lines)
        if(pt(i)%lines(j)%xs<=0.d0)cycle
        k=find_line(pt(i)%lines(j))
        if(k==0.or.pt(i)%cap<=0.d0)call fail('invalid capture line catalog')
        yields(k,i)=pt(i)%lines(j)%xs/pt(i)%cap
      enddo
      total(i)=sum(yields(:,i))+pt(i)%yc
    enddo
    if(n==0.and..not.hascontinuum)call fail('no capture photons in requested evaluation')
  end subroutine

  subroutine capture_prepare
    integer::i,idc
    if (.not. flagcaptureprimary) return

    if (Ltarget /= 0) then
      write(*,'(a)') &
 &      ' TEFAL-warning: explicit capture primaries not supported for excited targets; using legacy photons.'
      flagcaptureprimary = .false.
      return
    endif
    if(k0/=1.or..not.flaggpf.or..not.flagendfdet.or..not.flagblock) &
 &    call fail('requires neutron, detailed general-purpose data and block-format TALYS output')
    if(flaggam13.or.flaggamspec)call fail('requires gam13 n and gamspectrum n')
    if(adopt(6,102).or.any(adopt(12:15,102)))call fail('cannot also adopt external MT102 photon sections')
    if(numcut<1)call fail('empty incident grid')
    idc=-1
    do i=0,idnum
      if(idchannel(i)==0)then
        idc=i;exit
      endif
    enddo
    if(idc<0)call fail('no capture channel')
    allocate(pt(numcut))
    do i=1,numcut
      pt(i)%e=real(eninc(i),dbl)
      if(pt(i)%e<=0.d0)call fail('nonpositive incident energy')
      if(i>1)then
        if(pt(i)%e<=pt(i-1)%e)call fail('incident grid not strictly increasing')
      endif
    enddo
    call read_primary_file(idc)
    if (all(.not. pt%available) .or. all(pt%gam <= 0.d0)) then
      write(*,'(a)') &
 &      ' TEFAL-warning: no usable primary photon blocks; using legacy photons.'
      flagcaptureprimary = .false.
      deallocate(pt)
      return
    endif
    if (any((.not. pt%available) .and. pt%gam > 0.d0)) then
      call fail('Incomplete primary photon data on incident energy grid')
    endif
    call read_secondary_file
    call read_continuum_file
    call complete_spectra
    call build_catalog
    ready=.true.
    if(maxval(pt%weight)<=0.d0)write(*,'(a)') &
 &    ' TEFAL-warning: no EGAF-constrained source energy; exporting theoretical primary lines only.'
    write(*,'(a,i0,a,i0)') ' TEFAL: explicit capture gamma grid points=',size(pt),' discrete lines=',size(catalog)
  end subroutine

  subroutine make_output_grid
    integer::i,n,k
    real(sgl)::lo,hi,e
    if(.not.ready)call fail('capture data not prepared')
    if(allocated(outenergy))return
    if(.not.mtexist(3,102).or.NP(3,102)<2)call fail('missing MF3/MT102')
    lo=E3(102,1);hi=E3(102,NP(3,102))
    if(lo<=0._sgl.or.hi<=lo)call fail('invalid MF3 capture domain')
    n=size(pt)
    if(real(lo,dbl)>pt(1)%e*1.d6*(1.d0+gridtol).or.real(hi,dbl)<pt(n)%e*1.d6*(1.d0-gridtol)) &
 &    call fail('MF3 capture domain is narrower than primary input grid')
    allocate(outenergy(0),outindex(0))
    if(.not.same_energy(real(lo,dbl),pt(1)%e*1.d6))then
      outenergy=[outenergy,lo];outindex=[outindex,1]
    endif
    do i=1,n
      e=real(pt(i)%e*1.d6,sgl)
      if(i==1.and.same_energy(real(e,dbl),real(lo,dbl)))e=lo
      if(i==n.and.same_energy(real(e,dbl),real(hi,dbl)))e=hi
      outenergy=[outenergy,e];outindex=[outindex,i]
    enddo
    k=size(outenergy)
    if(outenergy(k)<hi)then
      outenergy=[outenergy,hi];outindex=[outindex,n]
      write(*,'(a)') ' TEFAL-warning: holding final capture photon yields and continuum shape to MF3 upper endpoint.'
    endif
    if(size(outenergy)<2)call fail('less than two ENDF photon grid points')
    do i=2,size(outenergy)
      if(outenergy(i)<=outenergy(i-1).or.endf(outenergy(i))==endf(outenergy(i-1))) &
 &      call fail('duplicate ENDF photon grid point')
    enddo
  end subroutine

  subroutine tab1(mf,ns,c1,c2,l1,l2,xx,yy,law)
    integer,intent(in)::mf,l1,l2,law
    integer,intent(inout)::ns
    real(sgl),intent(in)::c1,c2,xx(:),yy(:)
    integer::n,i,kv(2)
    real(sgl)::v(2*size(xx))
    n=size(xx)
    if(n/=size(yy).or.n<2)call fail('invalid TAB1')
    call hrwrite(c1,c2,l1,l2,1,n,MAT,mf,102,ns)
    kv=[n,law];call kwrite(2,kv,MAT,mf,102,ns)
    do i=1,n
      v(2*i-1)=xx(i);v(2*i)=yy(i)
    enddo
    call xwrite(2*n,v,MAT,mf,102,ns)
  end subroutine

  subroutine capture_write12
    integer::ns,k,n,i,j,lp,ind(size(catalog)),t
    real(sgl),allocatable::y(:)
    call make_output_grid
    ns=0;n=size(catalog)
    NK(12,102)=n+merge(1,0,hascontinuum)
    call hrwrite(ZA,AWR,1,0,NK(12,102),0,MAT,12,102,ns)
    if(NK(12,102)>1)call tab1(12,ns,0._sgl,0._sgl,0,0,outenergy,real(total(outindex),sgl),2)
    ! Traditional decreasing positive photon-energy order; continuum last.
    ind=[(i,i=1,n)]
    do i=1,n-1
      do j=i+1,n
        if(catalog(ind(j))%e<=catalog(ind(i))%e)cycle
        t=ind(i);ind(i)=ind(j);ind(j)=t
      enddo
    enddo
    do i=1,n
      k=ind(i);lp=1
      if(catalog(k)%parent==-1)lp=2
      call tab1(12,ns,real(catalog(k)%e*1.d6,sgl),real(catalog(k)%es*1.d6,sgl),lp,2, &
 &      outenergy,real(yields(k,outindex),sgl),2)
    enddo
    if(hascontinuum)then
      y=real(pt(outindex)%yc,sgl)
      call tab1(12,ns,0._sgl,0._sgl,0,1,outenergy,y,2)
    endif
    write(2,fmt=SEND)blank2,MAT,12,0,ns
    mfexist(12)=.true.;mtexist(12,102)=.true.
  end subroutine

  integer function positive_shape(j,continuum_only) result(src)
    integer,intent(in)::j
    logical,intent(in)::continuum_only
    integer::l,k
    src=j
    if(continuum_only)then
      if(pt(src)%yc>0.d0)return
    else
      if(total(src)>0.d0)return
    endif
    do l=1,size(pt)
      k=max(1,j-l)
      if(continuum_only)then
        if(pt(k)%yc>0.d0)then
          src=k;return
        endif
      else
        if(total(k)>0.d0)then
          src=k;return
        endif
      endif
      k=min(size(pt),j+l)
      if(continuum_only)then
        if(pt(k)%yc>0.d0)then
          src=k;return
        endif
      else
        if(total(k)>0.d0)then
          src=k;return
        endif
      endif
    enddo
    call fail('no positive distribution for zero-yield endpoint')
  end function

  subroutine capture_write15
    integer::ns,i,j,ne,kv(2)
    real(sgl)::e(2),p(2)
    if(.not.hascontinuum)return
    call make_output_grid
    ns=0;ne=size(outenergy)
    NK(15,102)=1
    call hrwrite(ZA,AWR,0,0,1,0,MAT,15,102,ns)
    e=[outenergy(1),outenergy(ne)];p=1._sgl
    call tab1(15,ns,0._sgl,0._sgl,0,1,e,p,2)
    call hrwrite(0._sgl,0._sgl,0,0,1,ne,MAT,15,102,ns)
    kv=[ne,2];call kwrite(2,kv,MAT,15,102,ns)
    do i=1,ne
      j=positive_shape(outindex(i),.true.)
      call tab1(15,ns,0._sgl,outenergy(i),0,0,real(pt(j)%edge*1.d6,sgl),real(pt(j)%density*1.d-6,sgl),1)
    enddo
    write(2,fmt=SEND)blank2,MAT,15,0,ns
    mfexist(15)=.true.;mtexist(15,102)=.true.
  end subroutine

  subroutine capture_write6
    integer::ns,ne,i,j,k,t,n,nc,nd,kv(2),ng,src,cs
    integer,allocatable::ind(:),group(:)
    real(sgl),allocatable::el(:),eg(:),vals(:),v(:)
    real(dbl)::denom,pc
    call make_output_grid
    ns=0;ne=size(outenergy);n=size(catalog)
    allocate(ind(n),el(n),group(n),eg(n),vals(n))
    do i=1,n
      ind(i)=i;el(i)=real(catalog(i)%e*1.d6,sgl)
      if(catalog(i)%parent==-1)el(i)=-el(i)
    enddo
    do i=1,n-1
      do j=i+1,n
        if(el(ind(j))>=el(ind(i)))cycle
        t=ind(i);ind(i)=ind(j);ind(j)=t
      enddo
    enddo
    ! Coalesce only lines with identical formatted signed ENDF energies.
    nd=0
    do i=1,n
      k=ind(i)
      if(nd==0)then
        nd=1;eg(nd)=el(k)
      else if(endf(el(k))/=endf(eg(nd)))then
        nd=nd+1;eg(nd)=el(k)
      endif
      group(k)=nd
    enddo
    NK(6,102)=1
    ! Photon-only subsection: isotropic CM, LAW=1, histogram continuum.
    call hrwrite(ZA,AWR,0,2,1,0,MAT,6,102,ns)
    call tab1(6,ns,0._sgl,0._sgl,0,1,outenergy,real(total(outindex),sgl),2)
    call hrwrite(0._sgl,0._sgl,1,1,1,ne,MAT,6,102,ns)
    kv=[ne,2];call kwrite(2,kv,MAT,6,102,ns)
    do i=1,ne
      j=outindex(i)
      ! At zero total yield, use nearest positive-yield shape; the zero yield is unchanged.
      src=positive_shape(j,.false.)
      denom=total(src)
      if(denom<=0.d0)call fail('no positive capture photon multiplicity')
      vals=0._sgl
      do k=1,n
        vals(group(k))=vals(group(k))+real(yields(k,src)/denom,sgl)
      enddo
      pc=pt(src)%yc/denom
      cs=src
      if(hascontinuum)cs=positive_shape(src,.true.)
      nc=size(pt(cs)%edge)
      ng=nd+nc
      allocate(v(2*ng))
      do k=1,nd
        v(2*k-1)=eg(k);v(2*k)=vals(k)
      enddo
      do k=1,nc
        v(2*(nd+k)-1)=real(pt(cs)%edge(k)*1.d6,sgl)
        v(2*(nd+k))=real(pt(cs)%density(k)*pc*1.d-6,sgl)
      enddo
      call hrwrite(0._sgl,outenergy(i),nd,0,2*ng,ng,MAT,6,102,ns)
      call xwrite(2*ng,v,MAT,6,102,ns)
      deallocate(v)
    enddo
    write(2,fmt=SEND)blank2,MAT,6,0,ns
    mfexist(6)=.true.;mtexist(6,102)=.true.
  end subroutine
end module A1_capture_primary_mod
