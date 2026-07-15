% Yuan Xie 3038930130
% MATH 128A Programming Assignment 2

% Problem 2: Fixed point, secant and Newton method (c)

fprintf('\nBased on the data we get in part b:\n');

fprintf('\nFor fixed point iteration method, it strongly depends on the value of rho.\n');
fprintf('When rho is far away from 1, it is a relatively quick linear convergence.\n');
fprintf('However, When rho is close to 1, it is a very slow linear convergence.\n');
fprintf('Hundreds of iterations are even needed.\n');

fprintf('\nFor Newton method, it always converges quickly with a quadratic order of convergence.\n');
fprintf('It looks that Newton method does not depend on the value of rho.\n');
fprintf('Actually, only the choice of initial points can affect the validation of Newton method.\n');

fprintf('\nFor the secant method, it provides a good balance between speed and robustness.\n');
fprintf('Its order of convergence should be between linear and quadratic convergence.\n');
fprintf('It converges faster than fixed point iteration but slower than Newton method.\n');
fprintf('The choice of initial points is also crucial for the secant method to ensure convergence.\n');