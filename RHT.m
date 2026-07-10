function [x, loop, t] = RHT(y, Phi, K, rho, loopmax, epsilon)
% ReLU-based hard thresholding for non-negative sparse recovery.
%
% Inputs:
%   y        : Measurement vector.
%   Phi      : Sensing matrix.
%   K        : Target sparsity level.
%   rho      : Fixed gradient step size.
%   loopmax  : Maximum number of iterations.
%   epsilon  : Residual-norm stopping tolerance.
%
% Outputs:
%   x        : Recovered K-sparse non-negative signal.
%   loop     : Number of completed iterations.
%   t        : Runtime in seconds.

    start = clock;
    relu = @(x) max(0, x);
    n = size(Phi, 2);  
    x = zeros(n, 1);
    loop = 0;


    PhiTy = rho * (Phi' * y);
    save_norm = [];

    while norm(y - Phi * x) > epsilon && loop < loopmax
        % Gradient step followed by the ReLU projection in the RHT update.
        x = relu(x + PhiTy - Phi' * (rho * (Phi * x)));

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
