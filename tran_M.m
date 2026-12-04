function B = tran_M(A)
    % Compute the transpost tensor of A compatible with star_M-product, A^T,
	% defined by transposing each frontal slices 
	% Input:
	%	- A: tensor l x m x n
	% Output:
	%	- B: tensor m x l x n, the transpost of A
    l = size(A,1);
	m = size(A,2);
	n = size(A,3);
	
    B = zeros(m,l,n);
    for k = 1:n
        B(:,:,k) = double(A(:,:,k))';
    end
end
