%%
% Double Inverted Pendulum System Control 
% MENG 5043 Control System Design 
% Matthew Williams


%%
% Parameter values
syms x1 x2 x3 x4 x5 x6 u x4dot x5dot x6dot

M0=1.5;
M1=0.5;
M2=0.75;
L1=0.5;
L2=0.75;
g=9.8;


D1=M0+M1+M2;
D2=(M1/2+M2)*L1;
D3=M2*L2/2;
D4=(M1/3+M2)*L1^2;
D5=M2*L1*L2/2;
D6=M2*L2^2/3;
F1=(M1/2+M2)*L1*g;
F2=M2*L2*g/2;


D_theta =[D1, D2*cos(x2), D3*cos(x3);
   D2*cos(x2), D4, D5*cos(x2-x3);
   D3*cos(x2), D5*cos(x2-x3), D6];

C_theta=[0, -D2*sin(x2)*x5, -D3*sin(x3)*x6;
   0, 0, D5*sin(x2-x3)*x6;
   0, -D5*sin(x2-x3)*x5, 0];

G = [0; -F1*sin(x2); -F2*sin(x3)];

H = [1; 0; 0];


%%
% 1)System Analysis- equilibrium point and linearization
xdot = [x4; x5; x6];

f = inv(D_theta)*(H*u + C_theta*xdot + G);
eq=[0,0,0,0,0,0];
eq_u=0;
f_x=[x4;x5;x6;f(1);f(2);f(3)];

disp('equilibrium points');
disp(f_x)


disp('eq')
disp(eq)
disp(eq)

%%
% 2)Obtain the state-space model-A,B,C,D

x = [x1 x2 x3 x4 x5 x6];

A_sym = jacobian(f_x, x);
B_sym= jacobian(f_x, u);

A = double(subs(A_sym, [x1 x2 x3 x4 x5 x6 u], [eq,eq_u]));
B = double(subs(B_sym, [x1 x2 x3 x4 x5 x6 u], [eq,eq_u]));

disp('A matrix:');
disp(A);
disp('B matrix:');
disp(B);


C = eye(6);
D = zeros(6, 1);

disp('C matrix');
disp(C);
disp('D matrix');
disp(D);

disp('Eigenvalues:'), disp(eig(A))
%% 4) controller design- Design a proportional state-feedback controller
% using root-Locus

[b,a] = ss2tf(A, B, C, D);
sys_ol=ss(A,B,C,D);
tf_x1 = tf(b(1,:),a(1,:)); tf_x1 = minreal(tf_x1);
tf_x2 = tf(b(2,:),a(1,:)); tf_x2 = minreal(tf_x2);
tf_x3 = tf(b(3,:),a(1,:)); tf_x3 = minreal(tf_x3);
tf_x4 = tf(b(4,:),a(1,:)); tf_x4 = minreal(tf_x4);
tf_x5 = tf(b(5,:),a(1,:)); tf_x5 = minreal(tf_x5);
tf_x6 = tf(b(6,:),a(1,:)); tf_x6 = minreal(tf_x6);



figure(); rlocus(tf_x1); title("Root Locus Cart Position")
figure(); rlocus(tf_x2); title("Root Locus Pendulum 1 Angle")
figure(); rlocus(tf_x3); title("Root Locus Pendulum 2 Angle")
figure(); rlocus(tf_x4); title("Root Locus Cart Velocity")
figure(); rlocus(tf_x5); title("Root Locus Pendulum 1 Velocity")
figure(); rlocus(tf_x6); title("Root Locus Pendulum 2 Velocity")


%% 5) Controller design- simulate the closed-loop response

Ts=0.01;
t=0:Ts:10;


p_desired=[-4, -4.5, -5, -5.5, -6, -6.5];
K_stabilizing = place(A,B,p_desired);
eig(A - B*K_stabilizing)

sys_cl_stabilizing= ss((A-B*K_stabilizing), B, C, D);
[y_p,t_p,x_traj_stabilizing] = initial(sys_cl_stabilizing, [0,deg2rad(20),deg2rad(-10), 0, 0 ,0], 20);
simulateStabilizing = @(x0) lsim(sys_cl_stabilizing,0,t,x0);


figure();
for i = 1:6
   subplot(2,3,i)
   plot(t_p, y_p(:,i));
   xlabel("time"); ylabel("x" + i)
end
subplot(2,3,2); title("Response to Initial Conditions")

%% 6) Controller design- propportional state-feedback
% less than or equal to 4.6


poles_desired=[-4.6,-5.1,-4.8,-5,-5.5,-6];
K_fast=place(A,B,poles_desired);
eig(A - B*K_fast)

sys_cl_fast = ss(A-B*K_fast, B, C, D);
[y_p,t_c,x_traj_fast] = initial(sys_cl_fast, [0 deg2rad(20) deg2rad(-10) 0 0 0], 10);
simulateFast= @(x0) lsim(sys_cl_fast,0,t,x0);

figure();
for i = 1:6
   subplot(2,3,i)
   plot(t_c,x_traj_fast(:,i))
   xlabel("time"); ylabel("x" + i);
end
subplot(2,3,2); title("Fast Response (Ts < 1");

%% 7) Frequency Domain Analysis
TS_o = tf(sys_ol);
theta_ol1=TS_o(2,1);
theta_ol2=TS_o(3,1);

[GM_ol1, PM_ol1, Wcg_ol1, Wcp_ol1] = margin(theta_ol1);
[GM_ol2, PM_ol2, Wcg_ol2, Wcp_ol2] = margin(theta_ol2);

GM_ol=[GM_ol1,GM_ol2];
PM_ol=[PM_ol1,PM_ol2];

figure(); 
bode(theta_ol1);grid on
title("Bode Plots Theta 1 Open Loop")

figure();
bode(theta_ol2); grid on
title("Bode Plots Theta 2 Open Loop")

TS_c=tf(sys_cl_stabilizing);
theta_cl1 = TS_c(2,1);
theta_cl2 = TS_c(3,1);

[GM_cl1, PM_cl1, Wcg_cl1, Wcp_cl1] = margin(theta_cl1);
[GM_cl2, PM_cl2, Wcg_cl2, Wcp_cl2] = margin(theta_cl2);

GM_cl=[GM_cl1,GM_cl2];
PM_cl=[PM_cl1,PM_cl2];

figure(); 
bode(theta_cl1);grid on
title("Bode Plots Theta 1 closed Loop")

figure();
bode(theta_cl2); grid on
title("Bode Plots Theta 2 closed Loop")
%% 8) Design a loop-shaping controller - noise 

wc = 5;
noiseController = tf(wc,1);  
sys_cl_noise = series(noiseController, sys_cl_stabilizing);

Ts = 0.01;
t = 0:Ts:10;
x0 = [0 deg2rad(45) deg2rad(-45) 0 0 0 ];  % zero-mean Gaussian noise
u= 5*randn(size(t));


[y_traj_noise, t, x] = lsim(sys_cl_noise ,u , t, x0);
simulateNoise = @(u,t,x0) lsim(sys_cl_noise, u, t,x0);

figure();
for i = 1:6
    subplot(2,3,i);
    plot(t,y_traj_noise(:,i));
    xlabel('Time'); ylabel(['x' num2str(i)]);
    title('Loop-Shaping Noise Response');
end

