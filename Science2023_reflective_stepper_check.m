clear

%% Constants & Variables

C = 0.5;                         % Coupling ratio
beta = acos(sqrt(C));
N = 20;                          % Field columns are -N:N; Floquet sites are odd columns
M = 60;
phi = 0.5*pi;

xi = 2;                          % Nonlinear coefficient
P0 = 1;
idx_mode = 1:10;
rng(31)

%% Propagation Operator

% UF is the linear two-roundtrip Floquet map.  It must not include Kerr phase.
[UF, site_col] = build_UF_from_linear_stepper(N,beta,phi);

unitary_err = norm(UF'*UF-eye(size(UF)),'fro')/size(UF,1);
normal_err = norm(UF'*UF-UF*UF','fro')/size(UF,1);
row_norm_err = max(abs(sum(abs(UF).^2,2)-1));
col_norm_err = max(abs(sum(abs(UF).^2,1)-1));
fprintf('UF unitary error = %.3e\n',unitary_err)
fprintf('UF normal error  = %.3e\n',normal_err)
fprintf('UF row/col norm error = %.3e / %.3e\n',row_norm_err,col_norm_err)
if unitary_err > 1e-10
    fprintf('Warning: this causal reflective stepper is not strictly unitary yet.\n')
end

%% Spectrum

% Linear modes are eigenvectors of the linear Floquet operator UF.
[V,value,State_L] = eig(UF,'vector');
[value_sorted,ind] = sort(real(-1i*log(value)),'descend');
State_R = V(:,ind);
State_L = State_L(:,ind);
value = value(ind);

for mode_num = 1:size(State_R,2)
    State_R(:,mode_num) = State_R(:,mode_num)/norm(State_R(:,mode_num));
end

gram_err = norm(State_R'*State_R-eye(size(UF)),'fro')/size(UF,1);
fprintf('State_R gram error = %.3e\n',gram_err)
if gram_err > 1e-10
    fprintf('Warning: eig right modes are not orthonormal; sum(c) is not guaranteed to equal real-space power.\n')
end

jxfigure(0.8)
plot(1:2*N+2,value_sorted/pi,'blue *')
xlabel('Mode number')
ylabel('\theta/\pi','FontWeight','bold')
xlim([0,2*N+2])

%% Distribution of eigenmode in real space

u_eig = zeros(1,2*N+1);
v_eig = zeros(1,2*N+1);

mode_num = 1;
psi = State_R(:,mode_num);
[~,imax] = max(abs(psi));
psi = psi*exp(-1i*angle(psi(imax)));

u_eig(site_col) = psi(2:2:end);
v_eig(site_col) = psi(1:2:end);
realuv = real(u_eig)-real(v_eig);

% jxfigure(0.8)
% bar(realuv)
% xlabel('Position')
% ylabel('Mode Distribution')

%% Pulse evolution

u = zeros(M,2*N+1);
v = zeros(M,2*N+1);

ck0 = zeros(2*N+2,1);
theta = 2*pi*rand(length(idx_mode),1);
ck0(idx_mode) = sqrt(P0/length(idx_mode)).*exp(1i*theta);

psi_selected = State_R*ck0;
u(1,site_col) = psi_selected(2:2:end);
v(1,site_col) = psi_selected(1:2:end);

phi_u = zeros(M,1);
phi_v = zeros(M,1);
for mm = 1:M
    if mod(mm,2)==1
        phi_u(mm) = -1/2*phi; phi_v(mm) = 1/2*phi;
    else
        phi_u(mm) = 1/2*phi; phi_v(mm) = -1/2*phi;
    end
end

for m = 2:M
    [u(m,:),v(m,:)] = one_roundtrip_nonlinear_reflective(u(m-1,:),v(m-1,:),N,beta,phi_u(m),phi_v(m),xi);
end

intu = abs(u).^2;
intv = abs(v).^2;
intuv = intu + intv;

jxfigure
plot(1:M,sum(intuv,2))
xlabel('Steps')
ylabel('Intensity')

%% Field pattern

jxfigure(0.8)
imagesc(-N:N,0:M-1,intuv)
xlim([-N,N])
ylim([0,M-1])
xlabel('Position')
ylabel('Intensity')
jxcolormap(2+1i)
colormap hot
jxcolorbar
set(gca,'ydir','normal')
jxfont('eps')

%% Distribution in mode space

c = zeros(M,2*(N+1));
for m = 1:2:M
    c(m,:) = project(u(m,:),v(m,:),value_sorted/pi,State_R,site_col);
end

jxfigure(1)
pcolor(1:length(value_sorted),1:2:M,c(1:2:M,:))
shading interp
jxcolorbar
xlabel('Mode Number')
ylabel('Steps m')

jxfigure
scatter(1:length(value_sorted),c(1,:))
xlabel('Mode Number')
ylabel('Occupation')

%% Internal energy U & Power P

P_real = sum(intuv,2);
P = sum(c,2);
U = sum(c.*value_sorted.',2);

jxfigure
plot(1:2:M,P_real(1:2:M),'k-o'); hold on
plot(1:2:M,P(1:2:M),'r-s')
xlabel('Mode number')
ylabel('P')
legend('Real-space power','Mode-space power')

jxfigure
plot(1:2:M,U(1:2:M))
xlabel('Mode number')
ylabel('U')

fprintf('Initial real/mode P = %.12g / %.12g\n',P_real(1),P(1))
fprintf('Final odd real/mode P = %.12g / %.12g\n',P_real(end-mod(M+1,2)),P(end-mod(M+1,2)))

%% Rayleigh-Jeans Distribution



%% Functions

function [UF,site_col] = build_UF_from_linear_stepper(N,beta,phi)

site_col = 1:2:2*N+1;
dim = 2*(N+1);
UF = zeros(dim,dim);

for jj = 1:dim
    psi0 = zeros(dim,1);
    psi0(jj) = 1;

    u0 = zeros(1,2*N+1);
    v0 = zeros(1,2*N+1);
    u0(site_col) = psi0(2:2:end);
    v0(site_col) = psi0(1:2:end);

    [u1,v1] = one_roundtrip_linear_reflective(u0,v0,N,beta, 1/2*phi,-1/2*phi);
    [u2,v2] = one_roundtrip_linear_reflective(u1,v1,N,beta,-1/2*phi, 1/2*phi);

    psi2 = zeros(dim,1);
    psi2(1:2:end) = v2(site_col).';
    psi2(2:2:end) = u2(site_col).';
    UF(:,jj) = psi2;
end

end

function [u_next,v_next] = one_roundtrip_nonlinear_reflective(u_prev,v_prev,N,beta,phi_u,phi_v,xi)

[u_next,v_next] = one_roundtrip_linear_reflective(u_prev,v_prev,N,beta,phi_u,phi_v);

% Kerr phase belongs only to real field propagation, not to UF.
if xi ~= 0
    u_next = u_next.*exp(1i*xi*abs(u_next).^2);
    v_next = v_next.*exp(1i*xi*abs(v_next).^2);
end

end

function [u_next,v_next] = one_roundtrip_linear_reflective(u_prev,v_prev,N,beta,phi_u,phi_v)

u_next = zeros(1,2*N+1);
v_next = zeros(1,2*N+1);

% Bulk causal update: u receives from n+1; v receives from n-1.
for n = -(N-2):1:(N-2)
    j = n+N+1;
    u_next(j) = (cos(beta)*u_prev(j+1) + 1i*sin(beta)*v_prev(j+1))*exp(1i*phi_u);
    v_next(j) = (1i*sin(beta)*u_prev(j-1) + cos(beta)*v_prev(j-1))*exp(1i*phi_v);
end

% Reflective edges: t(edge)=0, r(edge)=1 in the same causal convention.
u_next(1) = (cos(beta)*u_prev(2) + 1i*sin(beta)*v_prev(2))*exp(1i*phi_u);
v_next(1) = 0;

u_next(2) = (cos(beta)*u_prev(3) + 1i*sin(beta)*v_prev(3))*exp(1i*phi_u);
v_next(2) = (1i*u_prev(1))*exp(1i*phi_v);

u_next(2*N) = (1i*v_prev(2*N+1))*exp(1i*phi_u);
v_next(2*N) = (1i*sin(beta)*u_prev(2*N-1) + cos(beta)*v_prev(2*N-1))*exp(1i*phi_v);

u_next(2*N+1) = 0;
v_next(2*N+1) = (1i*sin(beta)*u_prev(2*N) + cos(beta)*v_prev(2*N))*exp(1i*phi_v);

end

function [c] = project(vec_u,vec_v,eigenvalue,eigenmode,site_col)

value = eigenvalue;
State_R = eigenmode;
c = zeros(1,length(value));

for mode_num = 1:length(value)
    u = zeros(size(vec_u));
    v = zeros(size(vec_v));
    u(site_col) = State_R(2:2:end,mode_num);
    v(site_col) = State_R(1:2:end,mode_num);
    innerproduct_u = vec_u*u';
    innerproduct_v = vec_v*v';
    c(mode_num) = abs(innerproduct_u+innerproduct_v)^2;
end

end
