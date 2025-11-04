module parametros
  implicit none
  real, parameter::g=9.81, tf=20.0,h=1E-2
  real, parameter::m1=1.0, m2=1.0, l1=1.5, l2=1.5
  real, parameter::t1_0=3.1416/6, t2_0=0.0, w1_0=0.0, w2_0=0.0
end module
  
program pia
  use parametros
  implicit none
  integer::n,i
  real::t1,t2,w1,w2,Y(4), t
  real::ener_t, e_ref, ener, e_0, err
  real::d2t1,d2t2,dt, x1, y1, y_f, x_f

  n = INT(tf/h)
  Y(1) = t1_0; Y(2) = t2_0
  Y(3) = w1_0; Y(4) = w2_0
  
  e_0 = ener(t1_0,t2_0,w1_0,w2_0)
  e_ref = m1*g*l1+m2*g*(l1+l2)
  
  open(1, file="theta_1.txt", action="write", status="replace")
  open(2, file="theta_2.txt", action="write", status="replace")
  open(3, file="xy_t=30,0.txt", action="write", status="replace")
  open(4, file="ener.txt", action="write", status="replace")
  
  do i=1, n+1
    t1 = Y(1); t2 = Y(2)
    w1 = Y(3); w2 = Y(4)
    x1 = x_f(t1,t2,w1,w2)
    y1 = y_f(t1,t2,w1,w2)
    
    
    ener_t = ener(t1,t2,w1,w2)
    
    err = ABS((ener_t-e_0)/e_ref)
    t = (i-1)*h
    write(1, '(F10.5, 2F20.8)')t, t1, w1
    write(2, '(F10.5, 2F20.8)')t, t2, w2
    write(3, '(2F20.8)')x1,y1
    write(4, '(2F20.8)')t, err
    
    call RK4(Y)
  end do  
  
  close(1); close(2); close(3); close(4)
  pause
end program pia 


subroutine RK4(Y)
  use parametros
  implicit none
  real::t1,t2,w1,w2,Y(4)
  real::dt,d2t1,d2t2
  real, dimension(4)::KT_1,KT_2,KW_1,KW_2
  integer::i,j
  
  t1 = Y(1); t2 = Y(2)
  w1 = Y(3); w2 = Y(4)

  
  do i=1, 4
    j=i-1  
    select case(i)
    case(1)
      KT_1(i) = dt(w1)
      KT_2(i) = dt(w2)
      KW_1(i) = d2t1(t1,t2,w1,w2)
      KW_2(i) = d2t2(t1,t2,w1,w2)
    case(2,3)
      KT_1(i) = dt(w1+h/2*KW_1(j))
      KT_2(i) = dt(w2+h/2*KW_2(j))
      KW_1(i) = d2t1(t1+h/2*KT_1(j),t2+h/2*KT_2(j),w1+h/2*KW_1(j),w2+h/2*KW_2(j))
      KW_2(i) = d2t2(t1+h/2*KT_1(j),t2+h/2*KT_2(j),w1+h/2*KW_1(j),w2+h/2*KW_2(j))
    case(4)
      KT_1(i) = dt(w1+h*KW_1(j))
      KT_2(i) = dt(w2+h*KW_2(j))
      KW_1(i) = d2t1(t1+h*KT_1(j),t2+h*KT_2(j),w1+h*KW_1(j),w2+h*KW_2(j))
      KW_2(i) = d2t2(t1+h*KT_1(j),t2+h*KT_2(j),w1+h*KW_1(j),w2+h*KW_2(j))
    end select
  end do
  
  do i=1, 4
    select case(i)
    case(1,4)
      Y(1) = Y(1) + h/6*KT_1(i)
      Y(2) = Y(2) + h/6*KT_2(i)
      Y(3) = Y(3) + h/6*KW_1(i)
      Y(4) = Y(4) + h/6*KW_2(i)
    case(2,3)
      Y(1) = Y(1) + h/3*KT_1(i)
      Y(2) = Y(2) + h/3*KT_2(i)
      Y(3) = Y(3) + h/3*KW_1(i)
      Y(4) = Y(4) + h/3*KW_2(i)
    end select
  end do
end subroutine


function dt(w)
  implicit none
  real::dt, w
  dt = w
  return 
end function

real function d2t1(t1,t2,w1,w2)
  use parametros
  implicit none
  real::t1,t2,w1,w2
  real::num,denom
  
  num = -m2*l2*w2**2*SIN(t1-t2)-0.5*m2*l1*w1**2*SIN(2*t1-2*t2)-(m1+m2)*g*SIN(t1)+m2*g*COS(t1-t2)*SIN(t2)
  denom = l1*(m1+m2*SIN(t1-t2)**2)
  d2t1 = num/denom
  return 
end function

real function d2t2(t1,t2,w1,w2)
  use parametros
  implicit none
  real::t1,t2,w1,w2
  real::num,denom
  
  num = (m1+m2)*l1*w1**2*SIN(t1-t2)+0.5*m2*l2*w2**2*SIN(2*t1-2*t2)-(m1+m2)*g*(SIN(t2)-COS(t1-t2)*SIN(t1))
  denom = l2*(m1+m2*SIN(t1-t2)**2)
  
  d2t2 = num/denom
  return 
end function

real function x_f(t1,t2,w1,w2)
  use parametros
  implicit none
  real::t1,t2,w1,w2
  x_f = l1*SIN(t1)+l2*SIN(t2)
  return
end function

real function y_f(t1,t2,w1,w2)
  use parametros
  implicit none
  real::t1,t2,w1,w2
  y_f = -l1*COS(t1)-l2*COS(t2)
  return
end function


real function ener(t1,t2,w1,w2)
  use parametros
  implicit none
  real::t1,t2,w1,w2,t_m1,t_m2,u,t
  t_m1=0.5*m1*((l1*w1*COS(t1))**2+(l1*w1*SIN(t1))**2)
  t_m2=0.5*m2*((l1*w1*COS(t1)+l2*w2*COS(t2))**2 + (l1*w1*SIN(t1)+l2*w2*SIN(t2))**2)
  
  t = t_m1 + t_m2
  u = -m1*g*l1*COS(t1)-m2*g*(l1*COS(t1)+l2*COS(t2))
  
  ener = t + u
  return
end function