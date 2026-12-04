clear all
close all
clc

% Video
v = VideoReader('traffic.mj2');
numFrames = 120;
videoData = zeros(120, 160, numFrames); % Iniziale: H x W x T

for i = 1:numFrames
    frame = readFrame(v);
    videoData(:,:,i) = double(rgb2gray(frame));
end

% Orientiring required: 160 x 120 x 120 (transposed lateral slices)
% Original: [120(H) x 160(W) x 120(T)] -> Permute to [160 x 120 x 120]
A = permute(videoData, [2, 1, 3]); 
[l, m, n] = size(A);

% Put A as a tensor, define the DFT matrix on the third dimension
A = tensor(A);
M = dctmtx(n);
A_hosvd = A;

% -------------------------------------------------------------------------
%								tr-tSVDM
% -------------------------------------------------------------------------

% apply the truncated tSVDM with a certain energy level
energy = 0.998;
[U,S,V,A_rec,CR] = tr_tSVDM(A,M,energy);

% do the transpose of the tensors to return to the original dimensions
A = tran_M(A);
A_rec = tran_M(A_rec);

% Computing ranks of every face of S in tra transformed domain: we shold
% have tha they decrease from 1 to n 
% I need Sf before the back-transformation with Minv, so I re-do some code

A_hat = prod_3(A, M);
ranks = zeros(1, 120);
all_s = [];
for i = 1:120
    [~, s_mat, ~] = svd(double(A_hat(:,:,i)), 'econ');
    s_diag = diag(s_mat);
    all_s = [all_s; s_diag];
end
s_sorted = sort(all_s, 'descend');
tau = s_sorted(find(cumsum(s_sorted.^2)/sum(s_sorted.^2) >= energy, 1));

for i = 1:120
    [~, s_mat, ~] = svd(double(A_hat(:,:,i)), 'econ');
    ranks(i) = sum(diag(s_mat) >= tau);
end

% Plot the ranks
figure(1)
plot(ranks, 'LineWidth', 2); 
grid on;
title('Ranks rho_i distribution in the DCT domain');
xlabel('Slice of S'); ylabel('Rank');

% Computing the relative error in the Frobenius Norm
RE = norm(A(:)-A_rec(:))/norm(A(:));
disp(RE)

% -------------------------------------------------------------------------
%								tr-HOSVD 1
% -------------------------------------------------------------------------
% Ranks 
k1 = l;
k2 = 25;
k3 = n;
ranks_hosvd = [k1, k2, k3]; 

% Compute the optimal approximation of rank k
T = tucker_als(A_hosvd, ranks_hosvd);

% Reconstruc the approximate tensor
A_hosvd_rec = double(full(T)); 

% do the transpose of the tensors to return to the original dimensions
At_hosvd = tran_M(A_hosvd);
A_hosvd_rec = tran_M(A_hosvd_rec);
% Compute the relative error and the compression ratio
RE_hosvd = norm(At_hosvd(:) - A_hosvd_rec(:)) / norm(At_hosvd(:))
CR_hosvd = (l*m*n)/((l*k1)+(m*k2)+(n*k3)+(k1*k2*k3))

% -------------------------------------------------------------------------
%								tr-HOSVD 2
% -------------------------------------------------------------------------
% Ranks 
k1 = 92;
k2 = 69;
k3 = 69;
ranks_hosvd = [k1, k2, k3]; 

% Compute the optimal approximation of rank k
T = tucker_als(A_hosvd, ranks_hosvd);

% Reconstruc the approximate tensor
A_hosvd_rec_2 = double(full(T)); 

% do the transpose of the tensors to return to the original dimensions

A_hosvd_rec_2 = tran_M(A_hosvd_rec_2);
% Compute the relative error and the compression ratio
RE_hosvd_2 = norm(At_hosvd(:) - A_hosvd_rec_2(:)) / norm(At_hosvd(:))
CR_hosvd_2 = (l*m*n)/((l*k1)+(m*k2)+(n*k3)+(k1*k2*k3))


% -------------------------------------------------------------------------
%							FIGURE TO COMPARE
% -------------------------------------------------------------------------
figure(2)
frames_to_show = [10, 54];

for i = 1:2
    f = frames_to_show(i);
    
    % Original 
    subplot(4,2,i);
    imshow(uint8(double(A(:,:,f))), []);			% note: uint8 -> color, i have to pass from a tensor to a multiarray (double)
    title(sprintf('Original - Frame %d', f));
    
    % Reconstructed tr-tSVDM
    subplot(4,2,i+2);
    imshow(uint8(double(A_rec(:,:,f))), []); 
    title(sprintf('Reconstructed tr-tSVDM \nFrame %d, CR = %f', f,CR));

	% Reconstructed tr-HOSVD 1
    subplot(4,2,i+4);
    imshow(uint8(double(A_hosvd_rec(:,:,f))), []); 
    title(sprintf('Reconstructed tr-HOSVD 1 \nFrame %d, CR = %f', f,CR_hosvd));
	
	% Reconstructed tr-HOSVD 2
	subplot(4,2,i+6)
	imshow(uint8(double(A_hosvd_rec_2(:,:,f))), []); 
    title(sprintf('Reconstructed tr-HOSVD 2 \nFrame %d, CR = %f', f, CR_hosvd_2));
end