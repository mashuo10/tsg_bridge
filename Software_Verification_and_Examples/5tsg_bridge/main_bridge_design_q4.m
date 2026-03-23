%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%Static calculation of a tensegrity bridge %%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% /* This Source Code Form is subject to the terms of the Mozilla Public
% * License, v. 2.0. If a copy of the MPL was not distributed with this
% * file, You can obtain one at http://mozilla.org/MPL/2.0/. 
%
% Steps of static calculation:
% 1.Specify material properties
% 2.Manual nodal position, connectivity specification
% 3.Boundary pinned nodes
% 4.Group of elements
% 5.Prestress design
% 6.Cross sectional area design
% 7.Generate input file of ANSYS (optional)
% 8.Mass matrix and damping matrix and Modal analysis (optional)
% 9.External force, forced motion of nodes, shrink of strings
% 10.Equilibrium calculation
% 11. Plot and make video, output data to TECPLOT(optional) 
clc;clearvars;close all;

% Specify material properties
[consti_data,Eb,Es,sigmab,sigmas,rho_b,rho_s]=material_lib('Steel_Q345','Steel_string');
material{1}='linear_elastic'; % index for material properties:'linear_elastic'， 'multielastic'， 'plastic'
material{2}=0; % index for considering slack of string (1) for yes,(0) for no (for compare with ANSYS)

% cross section design cofficient
thick=6e-3;        % thickness of hollow bar
hollow_solid=1;    % use hollow bar or solid bar in minimal mass design (1)hollow (0)solid
c_b=0.1;           % coefficient of safty of bars 0.5
c_s=0.2;           % coefficient of safty of strings 0.3

substep=10;                                     %荷载子步
lumped=0;               % use lumped matrix 1-yes,0-no
saveimg=1;              % save image or not (1) yes (0)no
savedata=1;             % save data or not (1) yes (0)no
savevideo=1;            % make video(1) or not(0)
gravity=0;              % consider gravity 1 for yes, 0 for no

%% N C of the structure
% Manually specify node positions
R=1*3; p=4; level=6;  h=27/level ;      % radius; height; number of edge, level
% beta=(0.5-1/p)*pi; 	% rotation angle
mix=1;   % mix rotational angel
add_str=1;      % add diagonal string
if add_str==1
    beta=15*pi/180;     % user define angle
else
beta=pi*(0.5-1/p); 	% rotation angle fixed
end
switch mix
    case 0

angle=kron(ones(1,level+1),2*pi*((1:p)-1)./p)+kron(0:level,beta*ones(1,p));
N=R*[cos(angle); sin(angle); zeros(1,p*(level+1))]+kron(0:level,[0;0;h]*ones(1,p));
N([2,3,1],:)=N;

% Manually specify connectivity indices.
C_s_in_h=[(1:p*(level+1))',kron(ones(level+1,1),[2:p,1]')+kron((0:level)',p*ones(p,1))];% bottom 

if add_str==1
C_s_in_v=[[(1:p*level)',(p+1:(level+1)*p)'];[(1:p*level)',kron(ones(level,1),[p,1:p-1]')+kron((1:level)',p*ones(p,1))]];% vertical 
else
C_s_in_v=[(1:p*level)',(p+1:(level+1)*p)'];% vertical 
end
C_b_in_d=[(1:p*level)',kron(ones(level,1),[2:p,1]')+kron((1:level)',p*ones(p,1))];% diagonal bar

    case 1

angle=pi/p-0.5*beta+kron((1).^[0:level],2*pi*((1:p)-1)./p)+kron(0.5*(1+(-1).^[1:level+1]),beta*ones(1,p));%%%%%%%%%%
N=R*[cos(angle); sin(angle); zeros(1,p*(level+1))]+kron(0:level,[0;0;h]*ones(1,p));

N([2,3,1],:)=N;           %rotate to horizontal
bsa=1;    %  Boundary string angle 1 for 45\deg, 0 for 0deg
N=[N,N(:,3)+[-h,-bsa*h,0]'];
N=[N,N(:,8)+[-2*h,bsa*h,0]'];
N=[N,N(:,27)+[h,-bsa*h,0]'];
N=[N,N(:,24)+[2*h,bsa*h,0]'];
% Manually specify connectivity indices.%%%%%%%%%%%%%%%%%%%%%%%%%
C_s_in_h=[(1:p*(level+1))',kron(ones(level+1,1),[2:p,1]')+kron((0:level)',p*ones(p,1))];% bottom bar

if add_str==1
C_s_in_v=[[(1:p*level)',(p+1:(level+1)*p)'];[(1:p*level)',kron(ones(level/2,1),([2*p,p+1:2*p-1,2*p+2:3*p,2*p+1])')+kron((0:level/2-1)',2*p*ones(2*p,1))]];% vertical 
C_s_in_v=[C_s_in_v;2 29;1 30;26 31;25 32]; % 斜拉索
else
C_s_in_v=[(1:p*level)',(p+1:(level+1)*p)'];% vertical 
C_s_in_v=[C_s_in_v;2 29;1 30;26 31;25 32]; % 斜拉索
end
C_b_in_d=[kron(ones(level/2,1),([1:p,p+2:2*p,p+1])')+kron((0:level/2-1)',2*p*ones(2*p,1)),...
   kron(ones(level/2,1),([p+2:2*p,p+1,2*p+1:3*p])')+kron((0:level/2-1)',2*p*ones(2*p,1))];% diagonal bar

end


% for i=1:p               % nodal coordinate matrix N
%     N(:,i)=R*[cos(2*pi*(i-1)/p),sin(2*pi*(i-1)/p),0];
% end
% for j=1:q-1
% for i=j*p+1:(j+1)*p
%     N(:,i)=[R*cos(2*pi*(i-1)/p+j*beta*pi/180),R*sin(2*pi*(i-1)/p+j*beta*pi/180),j*h];
% end
% end


C_b = tenseg_ind2C(C_b_in_d,N);
C_s= tenseg_ind2C([C_s_in_h;C_s_in_v],N);

C=[C_b;C_s];
[ne,nn]=size(C);        % ne:No.of element;nn:No.of node

% Plot the structure to make sure it looks right
tenseg_plot(N,C_b,C_s);

% title('Double layer prism');
% view([0,0]);
% view([90,0]);

%% Group information
%generate group index
% gr={(1:3);(4:6);(7:9);(10:12);(13:15);(16:18)};     % number of elements in one group
if add_str==1
gr={[1:level*p]';[level*p+1:(level+1)*p,2*level*p+1:2*level*p+p]';[(level+1)*p+1:2*level*p]';...
    [(2*level+1)*p+1:(3*level+1)*p]';[(3*level+1)*p+1:(4*level+1)*p]';[ne-3:ne]'};  
% %压杆、底部+顶部水平索、中部水平索、斜索、附加斜索  端部斜拉索 
else
  gr={[1:level*p]';[level*p+1:(level+1)*p,2*level*p+1:2*level*p+p]';[(level+1)*p+1:2*level*p]';...
    [(2*level+1)*p+1:(3*level+1)*p]';[ne-3:ne]'};   
end
% %压杆、底部+顶部水平索、中部水平索、斜索  端部斜拉索 
% gr={};
Gp=tenseg_str_gp(gr,C);    %generate group matrix
%% Boundary constraints  self-equilibrium
pinned_X=[3,4,27:32]'; pinned_Y=[3,4,27:32]'; pinned_Z=[3,4,27:32]';
[Ia,Ib,a,b]=tenseg_boundary(pinned_X,pinned_Y,pinned_Z,nn);

%% self-stress design
%Calculate equilibrium matrix and member length
[A_1a,A_1ag,A_2a,A_2ag,l,l_gp]=tenseg_equilibrium_matrix1(N,C,Gp,Ia);
%SVD of equilibrium matrix
[U1,U2,V1,V2,S1]=tenseg_svd(A_2ag);   
V2

%external force in equilibrium design
w0=-0e3*ones(numel(N),1); w0a=Ia'*w0;

%prestress design
index_gp=[1]'; % number of groups with designed force

fd=[-5e4]';                       % force in bar is given as -1000


% [q_gp,t_c,q,t]=tenseg_prestress_design(Gp,l,l_gp,A_1ag,V1(:,end),w0a,index_gp,fd);    %prestress design
[t_c,t]=tenseg_prestress_design2(Gp,l,l_gp,A_2ag,V2,w0a,index_gp,fd);    %prestress design

%plot again
index_b=find(t<0);              % index of bar in compression
index_s=setdiff(1:ne,index_b);	% index of strings

tenseg_plot_CTS2(N,C,index_b,Gp')




%% cross sectional design
index_b=find(t<0);              % index of bar in compression
index_s=setdiff(1:ne,index_b);	% index of strings
[A_b,A_s,A_gp,A,r_b,r_s,r_gp,radius,E,l0,rho,mass]=tenseg_minimass(t,l,Gp,sigmas,sigmab,Eb,Es,index_b,index_s,c_b,c_s,rho_b,rho_s,thick,hollow_solid);
A_gp
A_gp(end)=10e-4;        % Set the boundary string
A_gp(2)=5e-4; % Set the Top and bottom horizontal string
A_gp=A_gp*5;
A=Gp*A_gp;
r_gp(end)=sqrt(A_gp(end)/pi);

% Give initial prestress to boundary string
l0(end-3:end)=0.99*l0(end-3:end);
% plot again
t(end-3:end)=E(end-3:end).*A(end-3:end).*(l(end-3:end)-l0(end-3:end))./l0(end-3:end);

tenseg_plot_CTS2(N,C,index_b,Gp')


% % Plot the structure with radius
% R3Ddata.Bradius=r_b;
% R3Ddata.Sradius=r_s;
% R3Ddata.Nradius=max(r_b)*ones(nn,1);
% tenseg_plot(N,C_b,C_s,[],[],[],'Tensegrity bridge',R3Ddata);

% tenseg_plot(N,C_b(1,:),[],[],[],[],[],R3Ddata);
% axis off

%% mass matrix and damping matrix
M=tenseg_mass_matrix(mass,C,lumped); % generate mass matrix
% damping matrix
d=0;     %damping coefficient
D=d*2*max(sqrt(mass.*E.*A./l0))*eye(3*nn);    %critical damping

mass_gp=A_gp.*l_gp*7870
sum_mass=sum(mass)
out_info=[t_c*1e-3,r_gp*1e3,A_gp*1e6,l_gp,mass_gp]
%% mode analysis
num_plt=1:2;        % number of modes to plot
[V_mode,omega]=tenseg_mode(Ia,C,C_b,C_s,N(:),E,A,l0,M,num_plt,saveimg,10);

%% external force, forced motion of nodes, shrink of strings
ind_w=3*[1:nn-4]';w=-30e3*ones((nn-4),1);
ind_dnb=[]; dnb0=[];
ind_dl0=[]; dl0=[];
[w_t,dnb_t,l0_t,Ia_new,Ib_new]=tenseg_load_prestress(substep,ind_w,w,ind_dnb,dnb0,ind_dl0,dl0,l0,b,gravity,[0;9.8;0],C,mass);
% calculate external force and 
% ind_w=[];w=[];
% ind_dnb=1*3-2; dnb0=0.5;
% ind_dl0=[]; dl0=[];
% ind_w=[3*[4:6]'-2];w=[500*ones(3,1)];
% ind_dnb=4*3-2; dnb0=0.5;

%% input file of ANSYS
ansys_input_gp_00(N,C,A_gp,t_c,b,Eb,Es,rho_b,rho_s,Gp,index_s,find(t_c>0),ind_w,w,ind_dnb,dnb0,'tower_ansys');
% ansys_input_gp(N,C,A_gp,t_gp,b,Eb,Es,rho_b,rho_s,Gp,index_s,find(t_gp>0),'tower');

% 
fid11=fopen(['node','.scr'],'w');
fprintf(fid11,'_MULTIPLE _POINT\n');

num_out=[1:16,29,30]
for i=1:numel(num_out)

    fprintf(fid11,'%.2f,%.2f,%.2f  \n',N(:,num_out(i))');
end
fprintf(fid11,'\n');

fclose(fid11);





%% equilibrium calculation
% input data
data.N=N; data.C=C; data.ne=ne; data.nn=nn; data.Ia=Ia_new; data.Ib=Ib_new;
data.E=E; data.A=A; data.l0=l0; data.index_b=index_b; data.index_s=index_s;
data.consti_data=consti_data;   data.material=material; %constitue info
data.w_t=w_t;  % external force
data.dnb_t=dnb_t;% forced movement of pinned nodes
data.l0_t=l0_t;% rest length of members
data.substep=substep;    % substep
% nonlinear analysis
data_out=static_solver2(data);        %solve equilibrium using mNewton method

% data_out=static_solver(data);        %solve equilibrium using mNewton method
% data_out{i}=equilibrium_solver_pinv(data);        %solve equilibrium using mNewton method

t_t=data_out.t_out;          %member force in every step
n_t=data_out.n_out;          %nodal coordinate in every step
N_out=data_out.N_out;

%% plot member force 
tenseg_plot_result(1:substep,t_t([9:12],:),{'bar1','bar2','bar3','bar4'},{'Load step','Force (N)'},'plot_member_force.png',saveimg);
%% plot member force 
% tenseg_plot_result(1:substep,t_t([85:88],:),{'d_bar1','d_bar2','d_bar3','d_bar4'},{'Load step','Force (N)'},'plot_member_force.png',saveimg);
%% plot member force 
tenseg_plot_result(1:substep,t_t([61:64],:),{'string1','string2','string3','string4'},{'Load step','Force (N)'},'plot_member_force.png',saveimg);

%% Plot nodal coordinate curve X Y
tenseg_plot_result(1:substep,n_t([3*13],:),{'16Z'},{'Time (s)','Coordinate (m)'},'plot_coordinate.png',saveimg);
max_disp=n_t([3*13],end)-n_t([3*13],1)
%% Plot final configuration
% tenseg_plot_catenary( reshape(n_t(:,end),3,[]),C_b,C_s,[],[],[0,0],[],[],l0_ct(index_s,end))
% tenseg_plot( reshape(n_t(:,end),3,[]),C_b,C_s,[],[],[])
 j=linspace(0.01,1,3);
for i=1:3
    num=ceil(j(i)*size(n_t,2));
% tenseg_plot( reshape(n_t(:,num),3,[]),C_b,C_s,[],[],[]);
% tenseg_plot_CTS2(reshape(n_t(:,num),3,[]),C,index_b,Gp',[],[],[],[],[],t_t(:,num))
tenseg_plot_RDT(reshape(n_t(:,num),3,[]),C,zeros(nn),index_b,Gp',[],[],[],[],[],t_t(:,num),[],[])
axis off;
view(90,0);
end
%% save output data
if savedata==1
    save (['tower_static_',material{1},'.mat']);
end
%% make video of the dynamic
name=['tower_',material{1},'_slack_',num2str(material{2})];
tenseg_video_slack(n_t,C_b,C_s,l0_t,index_s,[],[],[],min(substep,50),name,savevideo,material{2})
% tenseg_video(n_t,C_b,C_s,[],min(substep,50),name,savevideo,R3Ddata);


%% linearized dynaimcs 
[A_lin,B_lin]=tenseg_lin_mtrx(C,N(:),E,A,l0,M,D,Ia,A_1a);