%-----------------------------------------------------------------------
% Xiaodong Zhang; Weihua Zhao
% 2026.08.13
%-----------------------------------------------------------------------
function R_new = compute_weighted_scores(R, A, G, params)
    for i = 1:n
        alpha = params.alpha(G(i));                        
        beta  = params.beta0 * exp(-params.gamma * A(i));    
        R_new(i,:) = alpha + beta * R(i,:);                 
    end
end
