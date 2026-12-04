clear all
close all
clc

% esempio di tr-tSVDM con multirank (rho_1,...,rho_n)

rho = [3,4,5];
l = 6;
m = 8;
n = 3;

A = tenzeros(l,m,n);
M = 8*eye(3);
A(:,:,1) = [1 2 3 4 5 6 7 8; 8 7 6 5 4 3 2 1; 1 0 2 0 3 0 4 0; 5 0 6 0 7 0 8 0; 0 8 0 7 0 6 0 5; 0 4 0 3 0 2 0 1];
A(:,:,2) = [4 6 1 7 3 8 5 9; 3 3 6 7 2 8 4 8; 2 5 8 2 8 4 6 3; 7 2 8 5 8 12 7 2; -5 1 6 2 7 2 6 -1; -3 6 2 7 9 4 1 0];
A(:,:,3) = [-1 -3 -5 -9 3 6 1 0; 8 4 10 4 7 22 64 9; 4 -2 5 8 -5 2 9 0; 0 2 8 5 0 1 3 5; 1 4 8 1 4 12 0 2; 9 0 2 0 4 5 2 1];
disp(A)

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
somma = 0;
for i = 1:n
	r = rank(double(A_hat(:,:,i)));
	[U, S, V] = svd(double(A_hat(:,:,i)));
    U_f(:, 1:size(U,2), i) = U;
    S_f(1:size(S,1), 1:size(S,2), i) = S;
    V_f(:, 1:size(V,2), i) = V;
	v = diag(double(S));
    alls = [alls; diag(double(S))];
	rhoi = rho(i);
	somm = 0;
	for k = 1 : r
		if (rhoi+k < r)
			somm = somm + sum(v(rhoi+k)^2);
		end
	end
	somma = somma + somm;
end

% Reordinate the vector of singular values in descend mode
s = sort(alls,'descend');
	% Preallocate tensors of the truncated U, S and V
	U_tr = tenzeros(l,l,n);
	S_tr = tenzeros(l,m,n);
	V_tr = tenzeros(m,m,n);

	% Truncating the tSVDM
	% total_params_kept = 0;
	for i = 1 : n
		% For every frontal face of S, set rhoi as number of singular 
		% values grater or equal to k
		rhoi = rho(i);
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
		
		%total_params_kept = total_params_kept + (l*rhoi + rhoi + m*rhoi);
	end
	% Transform-back to the original domain
	Minv = inv(M);
	U_tr = prod_3(U_tr,Minv)
	V_tr = prod_3(V_tr,Minv)
	S_tr = prod_3(S_tr,Minv)
	A_rec = prod_3(A_hat_rec, inv(M))

	norm(A_rec(:)-A(:),"fro")
	disp(somma)