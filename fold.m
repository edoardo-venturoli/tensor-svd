function [B] = fold(F,l)
	% Performs the fold operation from a vector/matrix F ln x m into a
	% tensor B l x m x n
	n = size(F,1)/l;
	m = size(F,2);

	B = tenzeros(l,m,n);
	for i = 1:n
        B(:,:,i) = F((i-1)*l+1:i*l, :);
	end
end