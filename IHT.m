function [x, loop, t] = IHT(y, Phi, K, mu, loopmax, epsilon)
% Iterative hard thresholding baseline for sparse signal recovery.
%
% Inputs:
%   y        : Measurement vector or matrix.
%   Phi      : Sensing matrix.
%   K        : Target sparsity level.
%   mu       : Gradient step size.
%   loopmax  : Maximum number of iterations.
%   epsilon  : Residual-norm stopping tolerance.
%
% Outputs:
%   x        : Recovered sparse signal.
%   loop     : Number of completed iterations.
%   t        : Runtime in seconds.

    start = clock;

    [~, y_columns] = size(y);
    n = size(Phi, 2);    
    x = zeros(n, y_columns);
    loop = 0;

    PhiTy = mu * (Phi' * y);  
    save_norm = [];           

    while norm(y - Phi * x) > epsilon && loop < loopmax     
        % Gradient step followed by hard thresholding.
        x = x + PhiTy - Phi' * (mu * (Phi * x));    

        [~, inds] = sort(abs(x), 'descend'); 
        x(inds(K+1:n)) = 0;

        % Track the residual norm for the stagnation test.
        save_norm = [save_norm, norm(y - Phi * x)];

        % Stop if the residual decreases too slowly over recent iterations.
        if loop >= 16
            if (save_norm(loop) / save_norm(loop - 15))^(1/15) > 0.999
                break;
            end
        end

        loop = loop + 1;    
    end

    t = etime(clock, start);  
end
