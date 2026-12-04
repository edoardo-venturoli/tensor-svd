function [U,S,V] = t_SVDM(A,M)
	% Performs the t-SVDM of the tensor A, i.e. the t-SVD of A under the
	% star_M-product.
	% Input:
	%	- A: tensor l x m x n
	%	- M: invertible matrix n x n
	% Output:
	%	- U: tensor l x l x n  star_M - unitary
	%	- V: tensor m x m x n  star_M - unitary
	%	- S: tensor l x m x n  f-diagonal 
	
	% product A x3 M
	A3 = prod_3(A,M);

	% dimensions of A
	l = size(A,1);
	m = size(A,2);
	n = size(M,1);

	% svd of each slice
	for i = 1 : n
		P = zeros(l,m);
		P = double(A3(:,:,i));
		[Um, Sm, Vm] = svd(P);
		Uf(:,:,i) = Um;
		Sf(:,:,i) = Sm;
		Vf(:,:,i) = Vm;
	end
	% define inverse of M
	Minv = inv(M);
	% inverse trasformation
	U = prod_3(Uf,Minv);
	S = prod_3(Sf,Minv);
	V = prod_3(Vf,Minv);
end