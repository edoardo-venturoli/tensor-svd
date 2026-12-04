function [C] = t_product(A,B)
	% Performs the t-product of two tensors A and B
	% Input:
	%	- A: tensor l x p x n
	%	- B: tensor p x m x n
	% Output:
	%	- C = tensor l x m x n
	% Recall: C = A*B = fold(bcirc(A)*unfold(B))
	
	l = size(A,1);
	C = fold(bcirc(A) * my_unfold(B),l);
end