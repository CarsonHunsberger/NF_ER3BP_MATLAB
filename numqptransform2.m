function x = numqptransform2(x,GenFuncEOMs,GenFuncEOMseval,flag,indarr)

    c = [0 1/5 3/10 4/5 8/9 1 1]';
        A = [0 0 0 0 0 0 0; 1/5 0 0 0 0 0 0; 3/40 9/40 0 0 0 0 0;
          44/45 -56/15 32/9 0 0 0 0; 19372/6561 -25360/2187 64448/6561 -212/729 0 0 0;
          9017/3168 -355/33 46732/5247 49/176 -5103/18656 0 0;
          35/384 0 500/1113 125/192 -2187/6784 11/84 0];
        b   = A(7,:)';
        b_e = [5179/57600 0 7571/16695 393/640 -92097/339200 187/2100 1/40]';
    
    for n=1:length(indarr)
        m = indarr(n);
        x = solve_ivp(@(t,x)GenFuncEOMseval(t,x,GenFuncEOMs{m}),[0 flag],x,c,A,b,b_e,1e-12,1e-16);
    end

end

function xfinal = solve_ivp(func, tspan, x0,c,A,b,b_e,RelTol,AbsTol)
    t0 = tspan(1); 
    tf = tspan(2);

    h = (tf - t0)/100;
    
    t = t0;
    x = x0;

    K = zeros(numel(x),7);
    
    while (tf - t)*sign(h) > 0
        if (h>0 && t + h > tf) || (h<0 && t + h < tf)
          h = tf - t;
        end
    
        for i = 1:7
          ti = t + c(i)*h;
          yi = x + h * (K * A(i,:).');
          K(:,i) = func(ti, yi);
        end
        
        y5 = x + h*(K * b);
        y4 = x + h*(K * b_e);
        
        err = abs(y5 - y4);
        tol = AbsTol + RelTol .* max(abs(x), abs(y5));
        err_n = max(err ./ tol);
        
        if err_n <= 1
          t = t + h;
          x = y5;
        end
        
        scale = 0.9 * err_n^(-0.2);
        scale = max(0.2, min(scale, 5));
        h = scale*h;
        if abs(h) < eps(t)
          error('Step size too small at t = %g.', t);
        end
    end
    
    xfinal = x;
end