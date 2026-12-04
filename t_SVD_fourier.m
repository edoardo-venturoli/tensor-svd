function [U,S,V] = t_SVD_fourier(A)
	% Performs the t-SVD with Fourier domain computation.
	% Input:
	%	- A: tensor l x m x n
	% Output:
	%	- U: tensor l x l x n orthogonal
	%	- S: tensor l x m x n f-diagonal
	%	- V: tensor m x m x n orthogonal
	
	% dimension of A
	l = size(A,1);
	m = size(A,2);
	n = size(A,3);
	
	% preallocate tensors
	U = tenzeros(l,l,n);
	S = tenzeros(l,m,n);
	V = tenzeros(m,m,n);
	
	% transform A into an array so i can compute fft
	A = double(A);
	Af = fft(A,[],3);

	% svd of each slices
	for i = 1 : n
		[Uf,Sf,Vf] = svd(Af(:,:,i));
		Um(:,:,i) = Uf;
		Sm(:,:,i) = Sf;
        Vm(:,:,i) = Vf;
	end

	% inverse transformation
	Uif = ifft(Um,[],3);
	Sif = ifft(Sm,[],3);
	Vif = ifft(Vm,[],3);

	% reallocate in tensors slices
	for i = 1 : n
		U(:,:,i) = Uif(:,:,i);
		S(:,:,i) = Sif(:,:,i);
		V(:,:,i) = Vif(:,:,i);
end

