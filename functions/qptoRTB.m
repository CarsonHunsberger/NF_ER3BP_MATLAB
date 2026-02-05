function result = qptoRTB(x,V,T1,D,P,a,mu)
Ptemp = real(cellmateval(P,x));
result = zeros(7,1);
result(1:6,1) = V*((T1*Ptemp*D*x(1:6,1))+[a-mu;0;0;0;a-mu;0]);
result(7,1) = x(7);
end