function [U_tr,S_tr,V_tr,A_rec,CR] = tr_tSVDM(A,M,energy)
	% Perform the truncated t-SVDM of A with a certain energy level.
	% Input:
	%	- A: l x m x n tensor
	%	- M: n x n invertible matrix
	%	- energy: level of energy on which we based the truncation (double)
	% Output:
	%	- U_tr, S_tr, V_tr: truncated matrix of the tSVDM. The truncation
	%	level can change due to the different truncation on each slice
	%	- A_rec: tensor A reconstructed from the truncated tSVDM
	%	- CR: compression ratio


	% Dimensions of A
	l = size(A,1);
	m = size(A,2);
	n = size(A,3);
	
	% Pass to the transformed domain: A_hat is a tensor!!
	A_hat = prod_3(A,M);
	
	% Preallocate array in the transformed domain
	U_f = zeros(l, l, n);
    S_f = zeros(l, m, n);
    V_f = zeros(m, m, n);
    alls = [];
    
	% compute the tSVD, i.e. SVD on every frontal face and then construct
	% the arrays U_f, S_f and V_f. Construct also the vector of all
	% singular values.
    for i = 1:n
        [U, S, V] = svd(double(A_hat(:,:,i)), 'econ');
        U_f(:, 1:size(U,2), i) = U;
        S_f(1:size(S,1), 1:size(S,2), i) = S;
        V_f(:, 1:size(V,2), i) = V;
        alls = [alls; diag(double(S))];
	end
	% Reordinate the vector of singular values in descend mode
	s = sort(alls,'descend');
	
	% search the first index k such that w_k / ||S_f||_F^2 > energy with
	% w_j = sum_{i=1}^j v_j
	livello_energia = cumsum(s.^2)/sum(s.^2);
	k = find(livello_energia >= energy,1);
	soglia = s(k);
	
	% Preallocate tensors of the truncated U, S and V
	U_tr = tenzeros(l,l,n);
	S_tr = tenzeros(l,m,n);
	V_tr = tenzeros(m,m,n);

	% Truncating the tSVDM
	total_params_kept = 0;
	for i = 1 : n
		% For every frontal face of S, set rhoi as number of singular 
		% values grater or equal to k
		ss = S_f(:,:,i);
		s = diag(ss);
		rhoi = sum(s >= soglia);
		% Truncate the frontal faces of U_f, S_f and V_f at rhoi
		U_tr(:,1:rhoi,i) = U_f(:,1:rhoi,i);
		S_tr(1:rhoi,1:rhoi,i) = S_f(1:rhoi,1:rhoi,i);
		V_tr(:,1:rhoi,i) = V_f(:,1:rhoi,i);
		
		% Recostruct also the ith frontal face of A now
		if rhoi > 0
			% Take the ith frontal face and only the truncated rows/columns 
			% Use double() so that every face is a 2d matrix
			Ui = double(U_tr(:, 1:rhoi, i));
			Si = double(S_tr(1:rhoi, 1:rhoi, i));
			Vi = double(V_tr(:, 1:rhoi, i));
			% Ui is 160 x rhoi, Si is rhoi x rhoi, Vi is 120 x rhoi
			% Do matrix-by-matrix product
			A_hat_rec(:,:,i) = Ui * Si * Vi';
		else
			% Otherwise let 0
			A_hat_rec(:,:,i) = zeros(l, m);
		end
		
		total_params_kept = total_params_kept + (l*rhoi + rhoi + m*rhoi);
	end
	% Transform-back to the original domain
	Minv = inv(M);
	U_tr = prod_3(U_tr,Minv);
	V_tr = prod_3(V_tr,Minv);
	S_tr = prod_3(S_tr,Minv);
	A_rec = prod_3(A_hat_rec, inv(M));

	% Compute the compression ratio CR: (original dimensions)/(param. kept)
    CR = (l * m * n) / total_params_kept;
end