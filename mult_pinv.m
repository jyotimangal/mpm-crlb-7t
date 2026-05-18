function cov = mult_pinv(F)
    [dim1,dim2,dim3,dim4] = size(F);
    cov = zeros([dim1 dim2 dim3 dim4]);
    if dim1 == dim2
        for i = 1:dim3
            for j = 1:dim4
            cov(:,:,i,j) = pinv(F(:,:,i,j), 10e-40);
            %cov(:,:,i,j) = inv(F(:,:,i,j));
            end
        end
    else
        msg = 'First two dimensions of matrix are not same';
        error(msg)
    end
end
    