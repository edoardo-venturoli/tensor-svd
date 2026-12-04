function [C] = t_product_fourier(A,B)
	% Compute the t-product with the Fourier algorithm
	% Input:
	%	- A: tensor l x p x n
	%	- B: tensor p x m x n
	% Output: 
	%	- C: tensor l x m x n
	l = size(A,1);
	p = size(A,2);
	n = size(A,3);
	p2 = size(B,1);
	m = size(B,2);
	n2 = size(B,3);

    if p ~= p2 || n ~= n2
        error('Dimension mismatch in tprod');
    end

    Ahat = fft(double(A),[],3);
    Bhat = fft(double(B),[],3);

    Chat = zeros(l,m,n);

    for i = 1:n
        Chat(:,:,i) = Ahat(:,:,i) * Bhat(:,:,i);
    end
	
	C = tenzeros(l,m,n);
    C = real(ifft(Chat,[],3));
end