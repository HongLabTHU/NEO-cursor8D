function error_ellipse(x, y, ax, Facecolor, alpha)


n = length(x);
mean_x = mean(x);
mean_y = mean(y);
covariance = cov(x, y);
[eigvec, eigval] = eig(covariance);

% Semi-axis lengths from chi-square quantile (alpha = coverage probability)
chi_square_val = sqrt(chi2inv(alpha, 2));  % e.g. alpha=0.5 gives 50% ellipses; sqrt(2.4477) ~ 95% z-radius
a = chi_square_val * sqrt(eigval(1, 1));
b = chi_square_val * sqrt(eigval(2, 2));

% Rotation angle of the principal axis
theta = atan2(eigvec(2, 1), eigvec(1, 1));

% Parametric ellipse in axis-aligned coordinates
t = linspace(0, 2*pi, 100);
ellipse_x = a * cos(t);
ellipse_y = b * sin(t);

% Rotate the ellipse into data coordinates
R = [cos(theta) -sin(theta); sin(theta) cos(theta)];
ellipse_coords = R * [ellipse_x; ellipse_y];

% Draw the filled ellipse on axes ax
fill(ax, mean_x + ellipse_coords(1, :), mean_y + ellipse_coords(2, :), Facecolor, ...
    'EdgeColor', 'none', ...
    'FaceAlpha', 0.2);

end
