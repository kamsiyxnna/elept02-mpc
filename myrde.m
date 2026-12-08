function [Ks, Pis] = myrde(A,B,Q,R,P,N)

Ks = cell(1,N);
Pis = cell(1,N);

Pi = P;
for i = 1:N
    K = -(R + B'*Pi*B)\B'*Pi*A;
    Pi = Q + A'*Pi*A + A'*Pi*B*K;
    Ks{1,i} = K;
    Pis{1,i} = Pi;
end

end