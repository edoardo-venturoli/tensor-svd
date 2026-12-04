function C = bcirc(A)
	% Compute a block circulant matrix from the frontal slices of A, i.e.
	% [ A(1)  A(n)  A(n-1)  ...  A(2)  \\ A(2)  A(1)  A(n) ...  A(3)
	% \\ ... A(n)  A(n-1) ...  A(2)  A(1)]
	% Input:
	%	- A: tensor l x m x n
	% Output:
	%	- C: block circulant matrix ln x mn
    l = size(A,1);
	m = size(A,2);
	n = size(A,3);
    C = zeros(l*n, m*n);

    for i = 1:n
        for j = 1:n
            idx = mod(i-j, n) + 1;
            C((i-1)*l+1:i*l, (j-1)*m+1:j*m) = A(:,:,idx);
        end
    end
end
