% Image Deblurring (t-SVD) 
clear all 
close all
clc

% Load image
I = im2double(imread('luna2.jpeg'));
if size(I,3) > 1
    I = rgb2gray(I);
end
[m,n] = size(I);

% Gaussian kernel
k = 30; sigma = 6;
x = (-(k-1)/2:(k-1)/2)';
h = exp(-x.^2/(2*sigma^2));
h = h / sum(h);

% Blur
I_blur = zeros(m,n);
for j = 1:n
    I_blur(:,j) = conv(I(:,j), h, 'same');  % blur 1D sulle righe
end

% Tensor B ∈ R^{m x 1 x n} for deblur
B = permute(I_blur, [1 3 2]);  % m x 1 x n

% Construction of A as diagonal tensor with kernel's FFT
H = fft([h; zeros(m-length(h),1)]);  % FFT lunghezza m
A = zeros(m,m,n);
for j = 1:n
    A(:,:,j) = diag(H);
end

% Correct deblurring after blur
Xrec = zeros(m,1,n);
lambda = 1e-4;

for j = 1:n
    bj = B(:,1,j);							% blurred column
    H = fft([h; zeros(m-length(h),1)]);		% FFT of kernel
    bj_hat = fft(bj);

    % Tikhonov in sequence
    x_hat = conj(H) ./ (abs(H).^2 + lambda) .* bj_hat;

    Xrec(:,1,j) = real(ifft(x_hat));
end

I_rec = squeeze(Xrec(:,1,:));


% Result
figure;
subplot(1,3,1), imshow(I,[]), title('Original');
subplot(1,3,2), imshow(I_blur,[]), title('Blurred');
subplot(1,3,3), imshow(I_rec,[]), title('Deblurred');

norm(I(:)-I_rec(:))/norm(I(:))