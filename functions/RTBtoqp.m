function result = RTBtoqp(x,P,Dinv,T1inv,Vinv,a,mu,J6)
Pinv = -J6*real(cellmateval(P,x))'*J6;
result = zeros(7,1);
result(1:6,1) = Dinv*Pinv*T1inv*Vinv*x(1:6,1) - Dinv*Pinv*T1inv*[a-mu;0;0;0;a-mu;0];
result(7,1) = x(7);
end