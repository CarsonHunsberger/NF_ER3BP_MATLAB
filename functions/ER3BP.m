function xdot = ER3BP(~,x,e,mu)
xdot = zeros(7,1);

ecosf = 1+e*cos(x(7));
r13 = sqrt((x(1)+mu)^2+x(2)^2+x(3)^2)^3;
r23 = sqrt((x(1)+mu-1)^2+x(2)^2+x(3)^2)^3;

xdot(1) = x(4);
xdot(2) = x(5);
xdot(3) = x(6);

xdot(4) = 2*x(5)+(1/ecosf)*(x(1)-(1-mu)*(x(1)+mu)/r13-mu*(x(1)+mu-1)/r23);
xdot(5) = -2*x(4)+(1/ecosf)*(x(2)-(1-mu)*x(2)/r13-mu*x(2)/r23);
xdot(6) = -x(3)+(1/ecosf)*(x(3)-(1-mu)*x(3)/r13-mu*x(3)/r23);

xdot(7) = 1;
end