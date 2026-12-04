function [B] = tran(A)
	% Compute the transpost tensor of A compatible with t-product, A^T, 
	% defined by transposing each frontal slices and then reversing the 
	% order of transposed frontal slices 2 through n
	% Input:
	%	- A: tensor l x m x n
	% Output:
	%	- B: tensor m x l x n, the transpost of A
	
	l = size(A,1);
	m = size(A,2);
	n = size(A,3);

	B = tenzeros(m,l,n);
	for i = 1 : n
		Ai = double(A(:,:,i));
		B(:,:,i) = Ai';
	end

	B(:,:,2:end) = B(:,:,end:-1:2);
end