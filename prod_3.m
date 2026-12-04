function [B] = prod_3(A,M)
	% Perform the x_3 product between A and M
	% Input
	%   - A: l x m x n tensor
	%   - M: n x n invertible matrix
	% Output:
	%   - B: l x m x n tensor

	l = size(A,1);
	m = size(A,2);
	n = size(A,3);

	B = zeros(l,m,n);
    for i = 1:l
        for j = 1:m
            B(i,j,:) = M * double(squeeze(A(i,j,:)));
        end
    end
end