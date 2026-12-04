clear all
close all
clc

A = tenrand(3,4,5);
M = eye(5);
disp(A)

 [U,S,V] = t_SVDM(A,M);
%[U,S,V] = t_SVD_fourier(A)

%A(:);
%VV = tran(tran(V));
%norm(V(:) - VV(:))

%C = bcirc(S)*my_unfold(tran(V))
%Arec = t_product(U,t_product(S,tran(V)))
Arec = star_M_prod(U,star_M_prod(S,tran_M(V),M),M)
norm(A(:)-Arec(:))

