clc;
% PLOTS 

% --- 1. CONTOUR PLOT ---
figure;
title('CONTOUR PLOT'); 

% Calculate plot limits
% Assuming xseq is 2xN (rows are variables, columns are iterations)
% If your matrix is transposed (Nx2), change (1,:) to (: ,1)
max_x1 = max(max(xseq_trun(1,:)), max(xseq(1,:)));
max_x2 = max(max(xseq_trun(2,:)), max(xseq(2,:))); 
min_x1 = min(min(xseq_trun(1,:)), min(xseq(1,:))); 
min_x2 = min(min(xseq_trun(2,:)), min(xseq(2,:)));

% Create grid
mesh_x = linspace(min_x1-1, max_x1+1, 100); 
mesh_y = linspace(min_x2-1, max_x2+1, 100); 
[X, Y] = meshgrid(mesh_x, mesh_y);

% --- FIX FOR RESHAPE ERROR ---
% Instead of using reshape on the whole matrix (which fails if f is not vectorized),
% we calculate Z1 point-by-point. This is safer.
Z1 = zeros(size(X));
for i = 1:size(X,1)
    for j = 1:size(X,2)
        % Pass the single point as a column vector
        Z1(i,j) = f([X(i,j); Y(i,j)]);
    end
end
% -----------------------------

[C1, ~] = contour(X, Y, Z1, 50); % 50 levels for better visibility
hold on;

start_point = [x0(1), x0(2)]; 

% Plot trajectories
plot([start_point(1), xseq(1, :)], [start_point(2), xseq(2, :)], 'b.-', 'LineWidth', 1, 'MarkerSize', 10);
plot([start_point(1), xseq_trun(1, :)], [start_point(2), xseq_trun(2, :)], 'm:*', 'LineWidth', 1, 'MarkerSize', 6);

% Legend
legend('LEVELS', 'MODIFIED', 'TRUNCATED', 'AutoUpdate', 'off');

% Plot Start and End points
final_point = [xk(1), xk(2)];
final_point_trun = [xk_trun(1), xk_trun(2)]; 

plot(start_point(1), start_point(2), 'o', 'MarkerSize', 7, 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'green');
plot(final_point(1), final_point(2), 'p', 'MarkerSize', 15, 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'blue');
plot(final_point_trun(1), final_point_trun(2), 'p', 'MarkerSize', 15, 'MarkerEdgeColor', 'black', 'MarkerFaceColor', 'red'); 

hold off;


% --- 2. SURF PLOT ---
figure;
title('SURF PLOT'); 
surf(X, Y, Z1, 'EdgeColor', 'none', 'FaceAlpha', 0.5);
hold on;

% --- FIX FOR Z-VALUES ON TRAJECTORIES ---
% f(xseq) will likely fail if f is not vectorized.
% We calculate Z values for the paths manually.

% Modified Newton Path
path_x = [x0(1), xseq(1,:)];
path_y = [x0(2), xseq(2,:)];
path_z = zeros(size(path_x));
for k = 1:length(path_x)
    path_z(k) = f([path_x(k); path_y(k)]);
end
plot3(path_x, path_y, path_z, 'k--*', 'LineWidth', 1.5);

% Truncated Newton Path
path_trun_x = [x0(1), xseq_trun(1,:)];
path_trun_y = [x0(2), xseq_trun(2,:)];
path_trun_z = zeros(size(path_trun_x));
for k = 1:length(path_trun_x)
    path_trun_z(k) = f([path_trun_x(k); path_trun_y(k)]);
end
plot3(path_trun_x, path_trun_y, path_trun_z, 'm:s', 'LineWidth', 1.5);

legend('FUNCTION', 'MODIFIED', 'TRUNCATED');
hold off;