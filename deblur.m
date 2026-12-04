function X = deblur(A, B, lambda)
% A : l x m x n blur tensor
% B : l x 1 x n blurred image tensor
% lambda : regolarization parameter
% X : m x 1 x n restored image tensor

    [U,S,V] = t_SVD_fourier(A);

    % U^T * B
    UtB = t_product_fourier(tran(U), B);

    % FFT along 3rd dimension
    Shat   = fft(double(S),[],3);
    UtBhat = fft(UtB,[],3);

    [k,~,n] = size(Shat);
    Xhat = zeros(size(UtBhat));

    for j = 1:n
        Sj = Shat(:,:,j);
        bj = UtBhat(:,:,j);

        s = diag(Sj);
        filt = s ./ (s.^2 + lambda);

        Xhat(:,:,j) = diag(filt) * bj;
    end

    % Back to tensor domain
    X = t_product_fourier(V, ifft(Xhat,[],3));
end
