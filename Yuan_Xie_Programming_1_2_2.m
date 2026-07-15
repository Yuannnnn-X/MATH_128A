% Yuan Xie 3038930130
% MATH 128A Programming Assignment 1

% Problem 2: Sequences

% Set the value of N
N = 40;
% Set a row vector with all initial values 0
a_vals = zeros(1,N);
% Use the function defined later to calculate a_n
for n = 1:N
    a_vals(n) = seq_term(n);
end


% Make table output
fprintf(' n   |      a_n\n');

% Make a for loop to show the result from a_1 to a_40
for n = 1:N
    % Show the result with a table
    fprintf('%3d  | %12.8f\n', n, a_vals(n));
end

% Guess the limit value
fprintf('When n goes to positive infinity, a_n turns to be 3.\n');
fprintf('Hence, we can guess that a = 3 in the question.\n');

% Plot ln(|a_n - a|) vs n
a = 3; % We have already known a = 3 based on the table
n = 1:N;
% Calculate each absolute error with abs()
errors = abs(a_vals - a);
plot(n, log(errors), 'bo-', 'LineWidth', 1.5); 
% Stay in the same graph
hold on;
% Add the line y = 3 − (ln2)n to the graph
y_reference = 3 - log(2)*n;
plot(n, y_reference, 'r--', 'LineWidth', 1.5);

% Add the necessary information for readers
xlabel('n');
ylabel('ln(|a_n - a|)');
title('Problem 2: Sequence Convergence');
legend('ln(|a_n - a|)','y = 3 - (ln 2)n','Location','best');
% Add the grid
grid on; 

% Guess for the $\beta_{n}$
fprintf('According to the graph, we can approximate:\n');
fprintf('ln(|a_n - a|) = 3 - (ln2)n \n');
fprintf('Therefore, |a_n - a| = e^[3 - (ln2)n] \n');
fprintf('|a_n - a| = (e^3) * (2^(-n)) \n');
fprintf('There exists a k such that |a_n - a| <= k * O(2^(-n)) \n');
fprintf('Hence, beta_{n} = 2^(-n) \n');



% Define a function to compute a_n 
% Define at the end of the file, otherwise make a new file
function a_n = seq_term(n)
    a_n = sqrt(1 + n);  
    % Define the special case
    if n == 1
        a_n = 1; 
    end
    % Construct the iteration structure
    for k = n-1:-1:2     
        a_n = sqrt(1 + k * a_n);
    end
end