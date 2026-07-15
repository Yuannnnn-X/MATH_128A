% Yuan Xie 3038930130
% MATH 128A Programming Assignment 1

% Problem 1: Extrema

% Make a prompt to input the parameters in the form of a vector
trials = [
   -1    2   -1    2   -1    1;
    1    2    1   -2   -1    1;
   -2    1    4    8   -4   -2;
   -1    2    1    0    1   -3;
 -0.3  0.6 1e-14   9   -3    0;
   -1    2    0    0    0  1.7;
    0    3   -3    9 -1e-14  0;
    0    1    0   -2    3   -1
];

% Set the names of the columns
fprintf('Trial |  x_min(all)          p(x_min)    x_max(all)             p(x_max)\n');
 
% Set the tolerance level to avoid round off error
tol = 1e-14;

% Make a for loop to run all the trials
for k = 1:size(trials,1)
    a = trials(k,1); b = trials(k,2);
    c = trials(k,3); d = trials(k,4);
    e = trials(k,5); f = trials(k,6);

    % Define the cubic polynomial function
    p = @(x) c*x.^3 + d*x.^2 + e*x + f;

    % Get the coefficients of the first derivative
    A = 3*c; 
    B = 2*d; 
    C = e;
    
    % This is for the special case the P is a constant function
    if abs(c)<tol && abs(d)<tol && abs(e)<tol
        pval = f;
        xmin_strs = {"all included points"};
        xmax_strs = {"all included points"};
        fprintf('%3d | %-20s %11f   %-20s %11f\n', ...
            k, xmin_strs{1}, pval, xmax_strs{1}, pval);
        % Jump to the next trial
        continue; 
    end

    % Create an empty array to contain these critcal points
    % Any detected critical points will be added into the array later
    crit_points = [];
        
    % To avoid round off error, use 1e-14 as a threshold
    % Any value smaller than 1e-14 is considered as 0
    if abs(A) < 1e-14
        % The derivative function is actually linear in this case
        if abs(B) > 1e-14
            crit_points = -C / B;
        end
        % abs(A) is not considered as 0 here
    else
        % Determinant
        D = B^2 - 4*A*C;
        % If D < 0, no critical points
        if D >= 0
            sqrtD = sqrt(D);
            %  Appropriate formulae to avoid unnecessary cancellation of digits
            if B >= 0
                % Based on the lecture
                x1 = (-B - sqrtD) / (2*A);
                x2 = (2*C) / (-B - sqrtD);
            else
                % Based on the lecture
                x1 = (-B + sqrtD) / (2*A);
                x2 = (2*C) / (-B + sqrtD);
            end
            crit_points = [x1, x2];
        end
    end

    % We only keep the valid critical points in the interval
    crit_points = crit_points(crit_points >= a & crit_points <= b);
        
    % We need to compare the two ends (a and b) and critical points
    candidates = [a, b, crit_points];
    % Calculate the corresponding values of the polynomial
    values = p(candidates);

    % Find the maximum value and minimum value 
    % with their indices in the array
    [pmin, ~] = min(values);
    [pmax, ~] = max(values);
    
    % We get the indices now and find the x_min and x_max
    idx_min_all = find(abs(values - pmin) <= tol);
    idx_max_all = find(abs(values - pmax) <= tol);
    
    % There might be multiple x_max or x_min
    xmin_all = candidates(idx_min_all);
    xmax_all = candidates(idx_max_all);
    % Change them into strings to make print easier
    xmin_strs = arrayfun(@(x)sprintf('%.6f',x), xmin_all, 'UniformOutput', false);
    xmax_strs = arrayfun(@(x)sprintf('%.6f',x), xmax_all, 'UniformOutput', false);

    fprintf('%3d | %-20s %11f   %-20s %11f\n', ...
        k, strjoin(xmin_strs, ', '), pmin, strjoin(xmax_strs, ', '), pmax);
end







% Plot the graph for trials 3 and 7
for trial_num = [3, 7]
    a = trials(trial_num,1); b = trials(trial_num,2);
    c = trials(trial_num,3); d = trials(trial_num,4);
    e = trials(trial_num,5); f = trials(trial_num,6);

    p = @(x) c*x.^3 + d*x.^2 + e*x + f;

    % Calculate the candidates again
    % Same as before
    A = 3*c; B = 2*d; C = e;
    crit_points = [];
    if abs(A) < 1e-14
        if abs(B) > 1e-14
            crit_points = -C / B;
        end
    else
        D = B^2 - 4*A*C;
        if D >= 0
            sqrtD = sqrt(D);
            if B >= 0
                x1 = (-B - sqrtD) / (2*A);
                x2 = (2*C) / (-B - sqrtD);
            else
                x1 = (-B + sqrtD) / (2*A);
                x2 = (2*C) / (-B + sqrtD);
            end
            crit_points = [x1, x2];
        end
    end
    crit_points = crit_points(crit_points >= a & crit_points <= b);
    candidates = [a, b, crit_points];
    values = p(candidates);

    [pmin, idx_min] = min(values);
    [pmax, idx_max] = max(values);
    xmin = candidates(idx_min);
    xmax = candidates(idx_max);

    % We now set the size of the graph
    x = linspace(a,b,400);
    y = p(x);

    % Create the figure
    figure;
    % Draw the curves, set the color and linewidth
    plot(x,y,'k-','LineWidth',2); 
    % Stay in the same graph
    hold on;
    % Plot all the candidates
    plot(candidates, values,'bo','MarkerSize',8,'MarkerFaceColor','c');
    % min
    plot(xmin,pmin,'ro','MarkerSize',12,'MarkerFaceColor','r'); 
    % max
    plot(xmax,pmax,'mo','MarkerSize',12,'MarkerFaceColor','m'); 
    % Label the x-axis and y-axis
    xlabel('x'); ylabel('p(x)');
    % Set the title of the graphs
    title(sprintf('Trial %d: extrema of p(x)', trial_num));
    % Add the legend to help readers understand
    legend('p(x)','candidates','min','max','Location','best');
    % Add the grid
    grid on;

    % Reserve some extra space to plot the extrema
    xlim([a-0.4, b+0.4]);   
    ylim([min(y)-0.2, max(y)+0.2]);

    % Mark the coordinates of the extrema in the graphs
    text(xmin+0.05, pmin-0.05, sprintf('(%.6f, %.6f)', xmin, pmin), ...
         'Color','r');
    text(xmax+0.05, pmax+0.05, sprintf('(%.6f, %.6f)', xmax, pmax), ...
         'Color','m');
end