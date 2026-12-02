module constants

 !Module containing all non-modifiable parameters.

use parameters

!-------------------------------------------------------------------------
 !Integer kind parameters used in contours.f90 and congen.f90:
 !  =>  dbleint represents up to 10^18
 !  =>  halfint represents up to 127
integer,parameter:: dbleint=selected_int_kind(16)
integer,parameter:: halfint=selected_int_kind(-1)

!-------------------------------------------------------------------------
 !Other integer parameters associated with resolution, etc:
! integer,parameter:: ngm1=numLatGridPts-1, ngp1=numLatGridPts+1, ngp2=numLatGridPts+2
! integer,parameter:: ntm2=numLongGridPts-2, ntm1=numLongGridPts-1, ntp1=numLongGridPts+1, ntp2=numLongGridPts+2

integer,parameter:: numGridPtsTot=numLatGridPts*numLongGridPts, nbytes=4*(numGridPtsTot+1)

integer,parameter:: deAliasMin=numLatGridPts+1-numLatGridPts/3, deAliasMax=numLatGridPts+1+numLatGridPts/3 
!      Wavenumbers between deAliasMin and deAliasMax are removed for de-aliasing;
!      this is done in longitude and in latitude (using great circles)

integer,parameter:: fineGridRatio=4, numFineLatGridPts=numLatGridPts*fineGridRatio, numFineLongGridPts=numLongGridPts*fineGridRatio
!      fineGridRatio:      Fine conversion grid ratio
!      numFineLongGridPts,numFineLatGridPts:  number of grid boxes in the x & y directions (fine grid)
integer,parameter:: ultraFineGridRatio=16,numUltraFineLongGridPts=ultraFineGridRatio*numLongGridPts, numUltraFineLatGridPts=ultraFineGridRatio*numLatGridPts
!      ultraFineGridRatio:      Ultra-fine conversion grid ratio (used in module congen.f90)
!      numUltraFineLongGridPts,numUltraFineLatGridPts:  number of grid boxes in the x & y directions (ultra-fine grid)

 !Maximum number of contour node points:
integer,parameter:: maxNodes=200*numGridPtsTot
 !Maximum number of contours:
integer,parameter:: maxConts=maxNodes/20+maxNodes/200
 !Maximum number of nodes on any single contour:
integer,parameter:: maxNodesOnCont=maxNodes/10
 !Maximum number of nodes in any contour level:
integer,parameter:: maxNodesOnQLvl=maxNodes/4

!-------------------------------------------------------------------------
 !Numerical constants:
double precision,parameter:: zero=0.d0,  one=1.d0, two=2.d0,  three=3.d0
double precision,parameter:: four=4.d0, five=5.d0, six=6.d0, twelve=12.d0
double precision,parameter:: f12=one/two,  f13=one/three,  f23=two/three
double precision,parameter:: f14=one/four, f32=three/two,  f43=four/three
double precision,parameter:: f56=five/six, f74=7.d0/four
double precision,parameter:: f16=one/six, f112=one/twelve, f1112=11.d0/twelve
double precision,parameter:: hpi=pi/two, twoPi=two*pi, fourpi=four*pi
double precision,parameter:: small=1.d-12, small3=small*small*small

!-------------------------------------------------------------------------
 !Grid spacing constants:
double precision,parameter:: halfXRange=pi, recipHalfXRange=one/(pi+small), oms=one-small
 !The "x" range is  -pi  <= x <=  pi   (longitude)
 !The "y" range is -pi/2 <= y <= pi/2  (latitude)
double precision,parameter:: ultraFineLongGridSpacing=twoPi/dble(numUltraFineLongGridPts), ultraFineLatGridSpacing=pi/dble(numUltraFineLatGridPts)

double precision,parameter:: longGridSpacing=twoPi/dble(numLongGridPts), recipLongGridSpacing=dble(numLongGridPts)/(twoPi+small)
double precision,parameter:: latGridOffset=(pi+longGridSpacing)/two 

 !Time step related parameters:
double precision,parameter:: halfDt=dt*f12, quarterDt=dt*f14
double precision,parameter:: recipHalfDt=one/halfDt, recipQuarterDt=one/quarterDt 

!-------------------------------------------------------------------------
 !Derived physical constants: 

 !Planetary rotation rate to ensure 1 unit of time is 1 "day":
double precision,parameter:: omega=two*pi, fpole=two*omega

 !Squared gravity wave speeds and their inverses in each layer:
double precision,parameter:: gravWaveSpeedSqrd1=gravity*hAvgLayer1, recipGravWaveSpeedSqrd1=one/gravWaveSpeedSqrd1 
double precision,parameter:: gravWaveSpeedSqrd2=gravity*hAvgLayer2, recipGravWaveSpeedSqrd2=one/gravWaveSpeedSqrd2

 !Mode -> layer coefficients needed in time stepping and height inversion:
double precision,parameter:: vertModeDet=vertMode1ProjCoeff1*vertMode2ProjCoeff2-vertMode1ProjCoeff2*vertMode2ProjCoeff1
double precision,parameter:: vertMode1InvProjCoeff1= vertMode2ProjCoeff2/vertModeDet, vertMode1InvProjCoeff2=-vertMode1ProjCoeff2/vertModeDet 
double precision,parameter:: vertMode2InvProjCoeff1=-vertMode2ProjCoeff1/vertModeDet, vertMode2InvProjCoeff2= vertMode1ProjCoeff1/vertModeDet

 !Inversed squared modal gravity wave speeds:
double precision,parameter:: recipGravWaveSpeedSqrdMode1=one/gravWaveSpeedSqrdMode1, recipGravWaveSpeedSqrdMode2=one/gravWaveSpeedSqrdMode2
 !the non-inverse are defined in parameters.f90 so perhaps this should be moved there too (if so, take care to avoid circular dependencies)

 !Constant offset to remove for defining available potential energy:
double precision,parameter:: availablePEOffset=hAvgLayer1**2+densityRatio*hAvgLayer2*(two*hAvgLayer1+hAvgLayer2)

 !Mean layer depth & mass ratio:
double precision,parameter:: layerhAvgRatio=hAvgLayer2/hAvgLayer1,layerMassRatio=densityRatio*layerhAvgRatio 
double precision,parameter:: layerMassNormFactor=one/(one+layerMassRatio) 

!-------------------------------------------------------------------------
 !For optional stochastic forcing; number of spherical harmonics needed:
integer,parameter:: numSpherHarms=maxSpherHarmDegree+1-minSpherHarmDegree+(maxSpherHarmDegree*(maxSpherHarmDegree+1)-minSpherHarmDegree*(minSpherHarmDegree-1))/2

!-------------------------------------------------------------------------
 !PV jump and its inverse:
double precision,parameter:: pvJump=two*fpole/dble(numContoursTot), recipPvJump=one/pvJump

!-------------------------------------------------------------------------
 !Logicals:
logical,parameter:: forcing=(rmsPvForcing > zero)
logical,parameter:: thermal=(thermDampRate1+thermDampRate2 > zero)

end module constants
