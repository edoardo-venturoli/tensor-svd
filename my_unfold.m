function [B] = my_unfold(A)
	% Performs the unfolding of a tensor A into a vector/matrix B
	% Input:
	%	- A: tensor l x m x n
	% Output:
	%	- B: vector/matrix nl x m

	l = size(A,1);
	m = size(A,2);
	n = size(A,3);

	B = zeros(l*n,m);

	for i = 1 : n
		Ai = double(A(:,:,i));
		B((i-1)*l+1:i*l, :) = Ai;
	end
end