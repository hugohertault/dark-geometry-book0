import sympy as sp
th=sp.symbols('theta',positive=True)
# closed-universe cycloid: r = A(1-cos th), t = B(th - sin th), GM = A^3/B^2
A,B=sp.symbols('A B',positive=True)
r=A*(1-sp.cos(th)); t=B*(th-sp.sin(th))
rdd=sp.diff(sp.diff(r,th)/sp.diff(t,th),th)/sp.diff(t,th)
print('cycloid eq r\'\' + GM/r^2 :',sp.simplify(rdd + A**3/B**2/r**2))
# nonlinear overdensity at turnaround theta=pi: 1+delta = (9/2)(th-sin)^2/(1-cos)^3
dl=sp.Rational(9,2)*(th-sp.sin(th))**2/(1-sp.cos(th))**3
print('1+delta at turnaround =',sp.simplify(dl.subs(th,sp.pi)), float(dl.subs(th,sp.pi)))
# linear overdensity: delta_lin = (3/5)(3/4)^{2/3}(th - sin th)^{2/3}
dlin=sp.Rational(3,5)*(sp.Rational(3,4))**sp.Rational(2,3)*(th-sp.sin(th))**sp.Rational(2,3)
print('delta_lin at turnaround',float(dlin.subs(th,sp.pi)),' at collapse',float(dlin.subs(th,2*sp.pi)), ' exact 3/20(12pi)^(2/3)=',float(sp.Rational(3,20)*(12*sp.pi)**sp.Rational(2,3)))
# series check small theta: delta nonlinear -> delta_lin
s=sp.series(dl-1,th,0,4).removeO(); sl=sp.series(dlin,th,0,4).removeO()
print('small-theta: nonlinear',sp.simplify(s),' linear',sp.simplify(sl))
