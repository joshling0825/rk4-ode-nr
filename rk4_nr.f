C ===============================================================
C  rk4_nr.f
C  使用 Numerical Recipes 的 rkdumb / rk4 求解二、三、四階 ODE 並驗算
C  (rk4.f, rkdumb.f 為書中原始檔，未做任何修改)
C
C  題1 (2階): y''+3y'+2y = exp(-3t),  y(0)=1,y'(0)=0
C             解析解 y = 2.5e^-t - 2e^-2t + 0.5e^-3t
C  題2 (3階): y'''+3y''+3y'+y = 0,    y(0)=1,y'(0)=y''(0)=0
C             解析解 y = (1+t+t^2/2) e^-t
C  題3 (4階): y''''+5y''+4y = 0,      y(0)=1,y'(0)=y''(0)=y'''(0)=0
C             解析解 y = (4cos t - cos 2t)/3
C
C  書中程式為單精度 REAL；以 -fdefault-real-8 編譯可把 REAL 提升
C  為倍精度而不必改動書中原始碼。
C  編譯: gfortran -O2 -fdefault-real-8 -std=legacy -o rk4_nr \
C            rk4_nr.f N_Recipe/rkdumb.f N_Recipe/rk4.f
C ===============================================================
      PROGRAM rk4nr
      IMPLICIT NONE
      INTEGER NMAX,NSTPMX
      PARAMETER (NMAX=50,NSTPMX=200)
      REAL xx(NSTPMX),y(NMAX,NSTPMX)
      COMMON /path/ xx,y
      EXTERNAL derivs1,derivs2,derivs3
      INTEGER id,n,j,k,ns,nsteps(3)
      REAL vstart(NMAX),d(0:4),emax(3),tend,x1,res,resmax,t,dy(NMAX)
      CHARACTER*34 names(3)
      DATA nsteps /10,20,40/
      names(1)="y''+3y'+2y = exp(-3t)"
      names(2)="y'''+3y''+3y'+y = 0"
      names(3)="y''''+5y''+4y = 0"
      x1=0.
      tend=2.
      DO 100 id=1,3
        n=id+1
C       初值取自解析解 t=0
        CALL exact(id,n,0.,d)
        DO 10 k=1,n
          vstart(k)=d(k-1)
10      CONTINUE
        WRITE(*,'(/,A,I1,A,I1,A,A)') '===== 題',id,' (',n,'階): ',
     &       names(id)
        WRITE(*,'(A,4F8.3)') '初值 y,y'',... = ',(vstart(k),k=1,n)
        DO 50 j=1,3
          ns=nsteps(j)
          IF (id.EQ.1) CALL rkdumb(vstart,n,x1,tend,ns,derivs1)
          IF (id.EQ.2) CALL rkdumb(vstart,n,x1,tend,ns,derivs2)
          IF (id.EQ.3) CALL rkdumb(vstart,n,x1,tend,ns,derivs3)
C         rkdumb 的結果在 COMMON /path/ : xx(k), y(i,k), k=1..ns+1
          emax(j)=0.
          DO 20 k=1,ns+1
            CALL exact(id,n,xx(k),d)
            emax(j)=MAX(emax(j),ABS(y(1,k)-d(0)))
20        CONTINUE
          IF (j.EQ.1) THEN
            WRITE(*,'(A)')
     &   '   t        RK4(h=0.2)        解析解          |誤差|'
            DO 30 k=1,ns+1
              CALL exact(id,n,xx(k),d)
              WRITE(*,'(F5.1,2X,F15.10,2X,F15.10,2X,1PE10.2)')
     &             xx(k),y(1,k),d(0),ABS(y(1,k)-d(0))
30          CONTINUE
          ENDIF
50      CONTINUE
        WRITE(*,'(A,1P3E11.3)')
     &       '最大誤差 (h=0.2,0.1,0.05): ',(emax(j),j=1,3)
        WRITE(*,'(A,2F8.3,A)')
     &       '誤差比 (理論≈16)         : ',emax(1)/emax(2),
     &       emax(2)/emax(3)
C       驗算: 解析解代回 ODE  F(t,y,...,y^(n-1)) - y^(n)
        resmax=0.
        DO 60 k=0,200
          t=k*tend/200.
          CALL exact(id,n,t,d)
          IF (id.EQ.1) CALL derivs1(t,d,dy)
          IF (id.EQ.2) CALL derivs2(t,d,dy)
          IF (id.EQ.3) CALL derivs3(t,d,dy)
          res=ABS(dy(n)-d(n))
          resmax=MAX(resmax,res)
60      CONTINUE
        WRITE(*,'(A,1PE10.2)') '解析解代回ODE最大殘差      : ',resmax
100   CONTINUE
      END

C --- 降階後的一階系統 (書中 derivs 的介面: derivs(x,y,dydx)) ---
      SUBROUTINE derivs1(x,y,dydx)
      REAL x,y(*),dydx(*)
      dydx(1)=y(2)
      dydx(2)=EXP(-3.*x)-3.*y(2)-2.*y(1)
      RETURN
      END

      SUBROUTINE derivs2(x,y,dydx)
      REAL x,y(*),dydx(*)
      dydx(1)=y(2)
      dydx(2)=y(3)
      dydx(3)=-3.*y(3)-3.*y(2)-y(1)
      RETURN
      END

      SUBROUTINE derivs3(x,y,dydx)
      REAL x,y(*),dydx(*)
      dydx(1)=y(2)
      dydx(2)=y(3)
      dydx(3)=y(4)
      dydx(4)=-5.*y(3)-4.*y(1)
      RETURN
      END

C --- 解析解及其 0..n 階導數 d(0:n) ---
      SUBROUTINE exact(id,n,t,d)
      INTEGER id,n,k
      REAL t,d(0:4),c(3),r(3),p,p1,p2,p3,e,pi
      DATA c /2.5,-2.,0.5/, r /-1.,-2.,-3./
      pi=4.*ATAN(1.)
      IF (id.EQ.1) THEN
        DO 10 k=0,n
          d(k)=c(1)*r(1)**k*EXP(r(1)*t)+c(2)*r(2)**k*EXP(r(2)*t)
     &        +c(3)*r(3)**k*EXP(r(3)*t)
10      CONTINUE
      ELSE IF (id.EQ.2) THEN
        e=EXP(-t)
        p=1.+t+0.5*t*t
        p1=1.+t
        p2=1.
        p3=0.
        d(0)=p*e
        d(1)=(p1-p)*e
        d(2)=(p2-2.*p1+p)*e
        d(3)=(p3-3.*p2+3.*p1-p)*e
      ELSE
        DO 20 k=0,n
          d(k)=(4.*COS(t+k*pi/2.)-2.**k*COS(2.*t+k*pi/2.))/3.
20      CONTINUE
      ENDIF
      RETURN
      END
