function Q = ROM(n,m)
% Random orthogonal n*m matrix, n >= m, Q'Q = I_m.

Q=rand(n,m)-1/2;

%Gram-Schmidt:

for k=1:m
    for l=1:k-1
        Q(:,k)=Q(:,k)-(Q(:,k)'*Q(:,l))*Q(:,l);
    end
    Q(:,k) = Q(:,k)/norm(Q(:,k));
end

end