function [C] = star_M_prod(A,B,M)
	% Permorms the star_M-product between tensors A and B, C = A*_M B
	% Input:
	%   - A: l x m x n tensor
	%   - B: m x p x n tensor
	%   - M: invertible matrix n x n
	% Output:
	%   - C: l x p x n tensor

	A3 = prod_3(A,M);
	B3 = prod_3(B,M);
	n = size(A,3);
	for i = 1 : n
		C(:,:,i) = double(A3(:,:,i))*double(B3(:,:,i));
	end
	C = prod_3(C,inv(M));
end