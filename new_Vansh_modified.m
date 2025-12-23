clear
close all
clc
%N = 50;
L = 1;
lid_velocity = 1;
N_c = 30; N_r = 30;
v = ones(N_r, N_c);
u = ones(N_r, N_c);
delta_x = L/(N_c);delta_y = L/(N_r);
error = 10;
tolerance = 1e-6;
tolerance_residual = 1e-6;
nu = 0.01; rho = 1000;
row_coeff_mat_top_row = make_row_coeff_mat(N_c, delta_x, delta_y,0); % 0 == top, 1 == interior, 2== bottom
row_coeff_mat_bottom_row = make_row_coeff_mat(N_c, delta_x, delta_y,2);
row_coeff_mat_interior = make_row_coeff_mat(N_c, delta_x, delta_y,1);
p = ones(N_r, N_c);
CFL = 0.3;        % you can use 0.2 – 0.5 normally
alpha = 0.2;    % Momentum
alpha_p = 0.8;  % Pressure
iter = 0;


while(error>tolerance)
    iter = iter + 1;

    umax = max(max(abs(u)));
    vmax = max(max(abs(v)));

    % 1. Convective Time Step Limits (CFL Condition)
    dt_conv_x = delta_x / (umax + 1e-9);
    dt_conv_y = delta_y / (vmax + 1e-9);

    % 2. Diffusive Time Step Limits (von Neumann stability)
    % A common, stable form for 2D is:
    dt_diff = 0.5 * (delta_x^2 * delta_y^2) / (nu * (delta_x^2 + delta_y^2));
    % A simpler, more restrictive (but safer) form is:
    % dt_diff_x = 0.5 * delta_x^2 / nu;
    % dt_diff_y = 0.5 * delta_y^2 / nu;
    % dt_diff = min(dt_diff_x, dt_diff_y);

    % 3. The true time step is the minimum of all stability criteria
    %    scaled by the CFL (which now truly acts as a safety factor)
    delta_t = CFL * min([dt_conv_x, dt_conv_y, dt_diff]);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % max_speed = max(max(sqrt(u.^2 + v.^2)));
    % if max_speed == 0
    %     delta_t = 0.1 * min(delta_x, delta_y)^2 / nu;
    % else
    %     delta_t_conv = 0.5 * min(delta_x, delta_y) / max_speed;
    %     delta_t_diff = 0.1 * min(delta_x, delta_y)^2 / nu;
    %     delta_t = min(delta_t_conv, delta_t_diff);
    % end
    % delta_t = min(delta_t, 0.01); % Additional safety limit

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % umax = max(max(abs(u)));
    % vmax = max(max(abs(v)));
    % 
    % if umax == 0, umax = 1e-12; end
    % if vmax == 0, vmax = 1e-12; end
    % 
    % 
    % dt_conv_x = delta_x / umax;
    % dt_conv_y = delta_y / vmax;
    % dt_diff_x = delta_x^2 / nu;
    % dt_diff_y = delta_y^2 / nu;
    % max_speed_magnitude = max(max(sqrt(u.^2 + v.^2 )));
    % delta_t = CFL*delta_y/(max_speed_magnitude+10^(-10));
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % delta_t = delta_t/100;
    % delta_t = CFL * min([dt_conv_x, dt_conv_y, dt_diff_x, dt_diff_y]);
    %%%%%%%%%%%%%%%%%%%

    v_old = v; u_old = u; p_old = p;
    % predict u velocity
    u_star = u; % Store the current velocity for prediction
    v_star = v;
    for(row = 1:N_r)
        for(col = 1:N_c)

            if(row == 1)
                u_n = lid_velocity; v_n = 0;
                if(col == 1)
                    u_e = (u(row,col+1)+u(row,col))/2; u_w = 0; u_s =  (u(row,col)+u(row+1,col))/2;
                    v_s = (v(row,col)+v(row+1,col))/2; v_e = (v(row,col+1)+v(row,col))/2; v_w = 0; 
                elseif(col == N_c)
                    u_e = 0; u_w = (u(row,col-1)+u(row,col))/2; u_s = (u(row,col)+u(row+1,col))/2;
                    v_s = (v(row,col)+v(row+1,col))/2; v_e = 0; v_w = (v(row,col-1)+v(row,col))/2;
                else
                    u_e = (u(row,col+1)+u(row,col))/2; u_w = (u(row,col-1)+u(row,col))/2; u_s = (u(row,col)+u(row+1,col))/2;
                    v_s = (v(row,col)+v(row+1,col))/2; v_e = (v(row,col+1)+v(row,col))/2; v_w = (v(row,col-1)+v(row,col))/2;
                end
            
            elseif(row == N_r)
                u_s = 0; v_s = 0; 
                if(col == 1)
                    u_e = (u(row,col+1)+u(row,col))/2; u_w = 0; u_n =  (u(row-1,col)+u(row,col))/2;
                    v_n = (v(row-1,col)+v(row,col))/2; v_e = (v(row,col+1)+v(row,col))/2; v_w =0;
                elseif(col == N_c)
                    u_e = 0; u_w = (u(row,col-1)+u(row,col))/2; u_n =  (u(row-1,col)+u(row,col))/2;
                    v_n = (v(row-1,col)+v(row,col))/2; v_e = 0; v_w = (v(row,col-1)+v(row,col))/2;
                else
                    u_e = (u(row,col+1)+u(row,col))/2; u_w = (u(row,col-1)+u(row,col))/2; u_n =  (u(row-1,col)+u(row,col))/2;
                    v_n = (v(row,col)+v(row-1,col))/2; v_e = (v(row,col+1)+v(row,col))/2; v_w = (v(row,col-1)+v(row,col))/2;
                end

            else
                if(col == 1)
                    u_e = (u(row,col+1)+u(row,col))/2; u_w = 0; u_n =  (u(row-1,col)+u(row,col))/2; u_s = (u(row,col)+u(row+1,col))/2;
                    v_n = (v(row-1,col)+v(row,col))/2; v_e = (v(row,col+1)+v(row,col))/2; v_w =0; v_s = (v(row,col)+v(row+1,col))/2;
                elseif(col == N_c)
                    u_e = 0; u_w = (u(row,col-1)+u(row,col))/2; u_n =  (u(row-1,col)+u(row,col))/2; u_s = (u(row,col)+u(row+1,col))/2;
                    v_n = (v(row-1,col)+v(row,col))/2; v_e = 0; v_w = (v(row,col-1)+v(row,col))/2; v_s = (v(row,col)+v(row+1,col))/2;
                else
                    u_e = (u(row,col+1)+u(row,col))/2; u_w = (u(row,col-1)+u(row,col))/2; u_n =  (u(row-1,col)+u(row,col))/2; u_s = (u(row,col)+u(row+1,col))/2;
                    v_n = (v(row,col)+v(row-1,col))/2; v_e = (v(row,col+1)+v(row,col))/2; v_w = (v(row,col-1)+v(row,col))/2; v_s = (v(row,col)+v(row+1,col))/2;
                end
                
            end

            u_star(row, col) = u(row,col) + (delta_t/(delta_y*delta_x))*( (-u_e^2+u_w^2)*delta_y + (-v_n*u_n+v_s*u_s)*delta_x  + ...
                nu*( (d_dx_e( row,col,u,u_e ) - d_dx_w( row,col,u,u_w ))*delta_y + (d_dy_n( row,col,u,u_n ) -d_dy_s( row,col,u,u_s ))*delta_x ) );
            v_star(row, col) = v(row,col) + (delta_t/(delta_y*delta_x))*( (-v_n^2+v_s^2)*delta_x + (-v_e*u_e+v_w*u_w)*delta_y  + ...
                nu*( (d_dx_e( row,col,v,v_e ) - d_dx_w( row,col,v,v_w ))*delta_y + (d_dy_n( row,col,v,v_n ) -d_dy_s( row,col,v,v_s ))*delta_x ) );

            %%%%%%%%%%%%%%%%%%%%%%%%%%%%% ---------------what alpha should
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%% I choose
            %u_star(row,col) = alpha*u_star(row,col) + (1-alpha)*u(row,col);
            %v_star(row,col) = alpha*v_star(row,col) + (1-alpha)*v(row,col);

        end
    end

    
    
    residual = 10; 
    while(residual>tolerance_residual)
        p_new = p;
        for(i=1:N_r)
            if(i == 1)
                x = solve_row(p_new,i,row_coeff_mat_top_row,u_star,v_star,delta_t,delta_y,rho);
            elseif(i==N_r)
                x = solve_row(p_new,i,row_coeff_mat_bottom_row,u_star,v_star,delta_t,delta_y,rho);
            else
                x = solve_row(p_new,i,row_coeff_mat_interior,u_star,v_star,delta_t,delta_y,rho);
            end
            p_new(i,1:N_c) = x(:)';
        end
        % residual = norm(p_new-p,'fro');
        % 
        % p = p_new;
        %p_new = p + alpha_p * (p_new - p);
        

        residual = norm(p_new - p, 'fro');
        p = p_new;

    end
    % residual = 10;
    % max_iter = 5000;
    % iter = 0;
    % omega = 1.3; % try 1.0..1.9 (SOR), 1.0 = no relaxation
    % 
    % while(residual > tolerance && iter < max_iter)
    %     iter = iter + 1;
    %     p_new = p;
    %     for i = 1:N_r
    %         if i == 1
    %             x = solve_row(p_new,i,row_coeff_mat_top_row,u_star,v_star,delta_t,delta_y,rho);
    %         elseif i == N_r
    %             x = solve_row(p_new,i,row_coeff_mat_bottom_row,u_star,v_star,delta_t,delta_y,rho);
    %         else
    %             x = solve_row(p_new,i,row_coeff_mat_interior,u_star,v_star,delta_t,delta_y,rho);
    %         end
    %         % SOR update (relaxation)
    %         p_new(i,1:N_c) = (1-omega)p_new(i,1:N_c) + omega(x(:))';
    %     end
    %     % residual: use relative or inf-norm if you prefer
    %     residual = norm(p_new - p, 'fro') / max(1e-12, norm(p_new,'fro'));
    %     p = p_new;
    % end
    % if iter==max_iter
    %     warning('Pressure solver reached max_iter without meeting tolerance.');
    % end

    
    %corrected u velocity
    for(row = 1:N_r)
        for(col = 1:N_c)
            if(col>1 && col<N_c )
                dp_dx = (p(row,col+1) - p(row,col-1))/(2*delta_x);
                u(row,col) = u_star(row,col) - (delta_t/rho)*dp_dx;
            end
            if(col == 1)
                dp_dx = (4*p(row,col+1) - p(row,col+2) - 3*p(row,col))/(2*delta_x);
                u(row,col) = u_star(row,col) - (delta_t/rho)*dp_dx;
            end
            if(col == N_c)
                dp_dx = (3*p(row,col) + p(row,col-2) - 4*p(row,col-1))/(2*delta_x);
                u(row,col) = u_star(row,col) - (delta_t/rho)*dp_dx;
            end
        end
    end
    %corrected v velocity
    for(row = 1:N_r)
        for(col = 1:N_c)
            if(row>1 && row<N_r )
                dp_dy = (p(row-1,col) - p(row+1,col))/(2*delta_y);
                v(row,col) = v_star(row,col) - (delta_t/rho)*dp_dy;
            end
            if(row == 1)
                dp_dy = (3*p(row,col) + p(row+2,col) - 4*p(row+1,col))/(2*delta_y);
                v(row,col) = v_star(row,col) - (delta_t/rho)*dp_dy;
            end
            if(row == N_r)
                dp_dy = (4*p(row-1,col) - p(row-2,col) - 3*p(row,col))/(2*delta_y);
                v(row,col) = v_star(row,col) - (delta_t/rho)*dp_dy;
            end
        end
    end
    u(1, 2:N_c-1) = (2*lid_velocity +u(2,2:N_c-1) )/3;   % Left
    u(N_r, 2:N_c-1) = u(N_r-1, 2:N_c-1)/3;  % Right
    u(1:N_r, 1) = u(1:N_r, 2)/3;   % Bottom
    u(1:N_r, N_c) = u(1:N_r, N_c-1)/3;
    v(1, 2:N_c-1) = v(2,2:N_c-1)/3;   % Left
    v(N_r, 2:N_c-1) = v(N_r-1, 2:N_c-1)/3;  % Right
    v(1:N_r, 1) = v(1:N_r, 2)/3;   % Bottom
    v(1:N_r, N_c) = v(1:N_r, N_c-1)/3;  % Top

    error = sqrt(sum((u - u_old).^2, 'all') + sum((v - v_old).^2, 'all')) / (N_r*N_c);

    % du = max(abs(u(:) - u_old(:)));
    % dv = max(abs(v(:) - v_old(:)));
    % dp = max(abs(p(:) - p_old(:)));
    % 
    % error = max([du, dv, dp]);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % du = max(abs(u(:) - u_old(:)));
    % dv = max(abs(v(:) - v_old(:)));
    % divergence = compute_divergence(u, v, delta_x, delta_y);
    % max_divergence = max(abs(divergence(:)));
    % 
    % error = max([du, dv, max_divergence]);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    
    error_u = sqrt(sum((u - u_old).^2, 'all')) / (N_r*N_c);
    error_v = sqrt(sum((v - v_old).^2, 'all')) / (N_r*N_c);
    error_p = sqrt(sum((p - p_old).^2, 'all')) / (N_r*N_c);
    error = max([error_u, error_v, error_p]);
    
    % Print after every 10 iterations
    if mod(iter, 10) == 0
        fprintf('Iteration %d: error_u = %.3e, error_v = %.3e, error_p = %.3e\n', ...
                iter, error_u, error_v, error_p);
    end

end
%%
p_ext = zeros(N_r + 2, N_c + 2);

% Fill interior with original p
p_ext(2:N_r+1, 2:N_c+1) = p;

% Extrapolate values for the new boundaries
% First row = second row
p_ext(1, :) = p_ext(2, :);

% Last row = second last row
p_ext(end, :) = p_ext(end-1, :);

% First column = second column
p_ext(:, 1) = p_ext(:, 2);

% Last column = second last column
p_ext(:, end) = p_ext(:, end-1);

% Extend to (N_r + 2, N_c + 2)
u_ext = zeros(N_r + 2, N_c + 2);  % Initialize with zeros

% Fill interior (2 to N_r+1, 2 to N_c+1)
u_ext(2:N_r+1, 2:N_c+1) = u;

% Set first row = 1, last row = 0, left and right border = 0
u_ext(1, :) = lid_velocity;
% rest are already 0 by initialization

% Replace u with extended version

% Repeat same for v

v_ext = zeros(N_r + 2, N_c + 2);
v_ext(2:N_r+1, 2:N_c+1) = v;
v_ext(1, :) = 0;

close all;
x_vec = linspace(delta_x/2, L - delta_x/2, N_c);      % left → right
x_vec = [0, x_vec, L];  % add 0 at the beginning and 1 at the end

y_vec = linspace(L - delta_y/2, delta_y/2, N_r);      % top → bottom
y_vec = [L, y_vec, 0];

[X, Y] = meshgrid(x_vec, y_vec);
%
% ---------------------------------------------------------
%                 u-velocity contour
% ---------------------------------------------------------
figure;
contourf(X, Y, u_ext, 40, 'LineStyle', 'none');
colorbar;
axis equal tight;
xlabel('x'); ylabel('y');
title('u Velocity Contour');

% ---------------------------------------------------------
%                 v-velocity contour
% ---------------------------------------------------------
figure;
contourf(X, Y, v_ext, 40, 'LineStyle', 'none');
colorbar;
axis equal tight;
xlabel('x'); ylabel('y');
title('v Velocity Contour');

% ---------------------------------------------------------
%           Velocity magnitude contour
% ---------------------------------------------------------
Vmag = sqrt(u_ext.^2 + v_ext.^2);

figure;
contourf(X, Y, Vmag, 40, 'LineStyle', 'none');
colorbar;
axis equal tight;
xlabel('x'); ylabel('y');
title('Velocity Magnitude Contour');

% ---------------------------------------------------------
%                  Pressure contour
% ---------------------------------------------------------
figure;
contourf(X, Y, p_ext, 40, 'LineStyle', 'none');
colorbar;
axis equal tight;
xlabel('x'); ylabel('y');
title('Pressure Contour');

% ---------------------------------------------------------
%                     Streamlines
% ---------------------------------------------------------
figure;
streamslice(X, Y, u_ext, v_ext);
axis equal tight;
xlabel('x'); ylabel('y');
title('Streamlines (CV Centers)');
%
% Plot u-velocity along the centerline (x = 0.5)

% center_col = round(N_c/2);
% 
% u_centerline = u(:, center_col);   % no flip needed now
% 
% % Plot
% figure;
% plot(u_centerline, y_vec, 'LineWidth', 2);
% xlabel('u velocity');
% ylabel('y (physical)');
% title('Centerline U-Velocity Profile');
% grid on;
%
center_col = round((N_c+2)/2);
u_centerline = u_ext(:, center_col);
figure;
plot(u_centerline, y_vec, 'LineWidth', 2);  hold on

tab_data = xlsread('plot_u_y_Ghia100.csv', 'A2:B18');
y_ghia = tab_data(:,1);
u_ghia = tab_data(:,2);

plot(u_ghia, y_ghia, 'o', 'LineWidth', 1)
xlabel('u')
ylabel('y')
title('Centerline U-Velocity Profile');
legend('Numerical', 'Benchmark', 'location', 'southeast')
%

center_row = round((N_r+1)/2);

v_centerline = v_ext(center_row,:);   % no flip needed now

% Plot
figure;
plot( x_vec,v_centerline ,'LineWidth', 2);
ylabel('v');
xlabel('x');
title('Centerline V-Velocity Profile');
grid on;
%%
% Additional visualization options:
% 
% % 1. Quiver plot with streamlines
% figure;
% quiver(X, Y, u_ext, v_ext, 1, 'k'); hold on;
% streamslice(X, Y, u_ext, v_ext, 1);
% axis equal tight;
% title('Velocity Vectors with Streamlines');
% 
% % 2. Streamline with arrowheads
% figure;
% [verts, averts] = streamslice(X, Y, u_ext, v_ext, 2);
% sl = streamline([verts averts]);
% set(sl, 'LineWidth', 0.5, 'Color', 'r');
% axis equal tight;
% title('Streamlines with Arrowheads');
% 
% % 3. Streamfunction contours (if 2D, incompressible)
% figure;
% % Approximate streamfunction (for visualization only)
% psi = zeros(size(u_ext));
% for i = 2:size(psi,1)
%     for j = 2:size(psi,2)
%         psi(i,j) = psi(i-1,j) - 0.5*(u_ext(i,j) + u_ext(i,j-1))*delta_y;
%     end
% end
% contour(X, Y, psi, 30, 'LineWidth', 1.5);
% axis equal tight;
% colorbar;
% title('Streamfunction Contours');
%%
function x = d_dx_e( row,col,phi,phi_e )
    N_c = size(phi,2);
    %N_r = size(u,1);
    delta_x = 1/(N_c);
    if(N_c == col)
        x = (8*phi_e + phi(row,col-1)-9*phi(row,col))/(3*delta_x);
    else
        x= (phi(row,col+1)-phi(row,col))/delta_x;
    end
end
function x = d_dx_w( row,col,phi,phi_w )
    N_c = size(phi,2);
    %N_r = size(u,1);
    delta_x = 1/(N_c);
    if(col == 1)
        x = (9*phi(row,col) - phi(row,col+1)-8*phi_w)/(3*delta_x);
    else
        x= (phi(row,col)-phi(row,col-1))/delta_x;
    end
end
function x = d_dy_n( row,col,phi,phi_n )
    %N_c = size(phi,2);
    N_r = size(phi,1);
    delta_y = 1/(N_r);
    if(row == 1)
        x = (8*phi_n + phi(row+1,col)-9*phi(row,col))/(3*delta_y);
    else
        x= (phi(row-1,col)-phi(row,col))/delta_y;
    end
end
function x = d_dy_s( row,col,phi,phi_s )
    %N_c = size(phi,2);
    N_r = size(phi,1);
    delta_y = 1/(N_r);
    if(row == N_r)
        x = (9*phi_s - phi(row-1,col)-8*phi(row,col))/(3*delta_y);
    else
        x= (phi(row,col)-phi(row+1,col))/delta_y;
    end
end
%%



function [x] = solve_row(p_new,i,row_coeff_mat,u_star,v_star,delta_t,delta_y,rho)
    b = row_sweep_col_b(p_new,i,u_star,v_star,delta_t,delta_y,rho);
    x = TDMA_solver(row_coeff_mat,b);
end

function [mat] = make_row_coeff_mat(N_c, delta_x, delta_y, type)
    mat = zeros(N_c,N_c);
    if(type~=1)
        mat(1,1) = -( 1/delta_x + 1/delta_y );
        mat(N_c,N_c) = -( 1/delta_x + 1/delta_y );
    else
        mat(1,1) = -( 1/delta_x + 2/delta_y );
        mat(N_c,N_c) = -( 1/delta_x + 2/delta_y );
    end
    mat(1,2) = 1/delta_x;
    mat(N_c,N_c-1) = 1/delta_x;

    left = 1; middle = 2; right =3; 
    for(j=2:N_c-1)
        if(type~=1)
            mat(j,middle)=-( 2/delta_x + 1/delta_y );
        else
            mat(j,middle)=-( 2/delta_x + 2/delta_y );
        end
        mat(j,left) = 1/delta_x; mat(j,right) = 1/delta_x;
        left = left+1; middle = middle+1; right = right+1;
    end
end

function[b]=row_sweep_col_b(p_new,i,u_star,v_star,delta_t,delta_y,rho)
    N_c=size(p_new,2);
    N_r=size(p_new,1);
    b = zeros(N_c,1);

    if(i == 1)
        for(j = 1:N_c)
            if(j==1)
                b(j,1) =  (rho/delta_t)*( (u_star(i,j)+u_star(i,j+1))/2 - (v_star(i,j)+v_star(i+1,j))/2 ) -p_new(i+1,j)/delta_y;
            elseif(j<N_c)
                b(j,1) = (rho/delta_t)*( (u_star(i,j+1)-u_star(i,j-1))/2 - (v_star(i,j)+v_star(i+1,j))/2 ) -p_new(i+1,j)/delta_y;
            else
                b(j,1)= -(rho/delta_t)*( (u_star(i,j)+u_star(i,j-1))/2 + (v_star(i,j)+v_star(i+1,j))/2 ) -p_new(i+1,j)/delta_y;
            end
        end
    elseif(i==N_r)
        for(j = 1:N_c)
            if(j==1)
                b(j,1) =  (rho/delta_t)*( (u_star(i,j)+u_star(i,j+1))/2 + (v_star(i,j)+v_star(i-1,j))/2 ) -p_new(i-1,j)/delta_y;
            elseif(j<N_c)
                b(j,1) = (rho/delta_t)*( (u_star(i,j+1)-u_star(i,j-1))/2 + (v_star(i,j)+v_star(i-1,j))/2 ) -p_new(i-1,j)/delta_y;
            else
                b(j,1)= (rho/delta_t)*( -(u_star(i,j)+u_star(i,j-1))/2 + (v_star(i,j)+v_star(i-1,j))/2 ) -p_new(i-1,j)/delta_y;
            end
        end
    else
        for(j = 1:N_c)
            if(j==1)
                
                b(j,1) =  (rho/delta_t)*( (u_star(i,j)+u_star(i,j+1))/2 + (v_star(i-1,j)-v_star(i+1,j))/2 ) -(p_new(i-1,j)+ p_new(i+1,j))/delta_y;
            elseif(j<N_c)
                b(j,1) = (rho/delta_t)*( (u_star(i,j+1)-u_star(i,j-1))/2 + (v_star(i-1,j)-v_star(i+1,j))/2 ) -(p_new(i-1,j)+ p_new(i+1,j))/delta_y;
            else
                b(j,1)= (rho/delta_t)*( -(u_star(i,j)+u_star(i,j-1))/2 + (v_star(i-1,j)-v_star(i+1,j))/2 ) -(p_new(i-1,j)+ p_new(i+1,j))/delta_y;
            end
        end
    end
end

function [x] = TDMA_solver(A,b)
    n = size(A,1);
    for(i = 2:n)
        factor = A(i,i-1)/A(i-1,i-1);
        A(i,i) = A(i,i) - A(i-1,i) * factor;
        b(i) = b(i) - b(i-1)*factor;
        A(i,i-1) = 0;
    end
  
    x = zeros(n,1);
    x(n) = b(n)/A(n,n); 
    for(i = n-1:-1:1)
        x(i) =(b(i) - A(i,i+1)*x(i+1) )/A(i,i);
    end
end