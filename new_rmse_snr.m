clear all;close all;
clc;
true_times=0;
false_times=0;
i=1;ii=1;
%m为信源数n为天线数k为采样数theta为入射角
times=500;m=8;n=64;k=40;start=-5;theta = [ 2 5.8 11.7 17 ];stop=5;%  -20:20:(m-1)*20-20theta = [2 5.8 11.7 17 20.3 -2 -5.8 -11.7 -17 -20.3]theta = [-60:5:(m-1)*5-60]10
%2 6 10 14 18 -2 -6 -10 -14 -18 22 -22 26 -26 0 -18, -12, -8, -3, -1, 1, 3, 8, 12, 18 2.5,7.5,12 
m_e=zeros(1,5);        M =m;               % 信源数目
        derad = pi/180;      %角度->弧度
        N = n;               % 阵元个数
        K =k;             % 快拍数

for snr=start:1:stop
    rmse_ls_RMT_true_times=0;coefficient_derivation_true_times=0;coefficient_derivation_2_true_times=0;rmse_ls_heur_true_times=0;rmse_ls_mdl_true_times=0;coefficient_derivation_4_true_times=0;
    rmse_ls_test_true_times=0;rmse_mdl_true_times=0;rmse_self_load_true_times=0;rmse_gde_true_times=0;rmse_in_self_load_true_times=0;
    for i=1:times
        M =m;               % 信源数目
        derad = pi/180;      %角度->弧度
        N = n;               % 阵元个数
        K =k;             % 快拍数
        dd = 0.5;            % 阵元间距
        d=0:dd:(N-1)*dd;SNR=snr;%
        A=exp(-1i*2*pi*d.'*sin(theta*derad));  %方向矢量
        
  %        power=[0.6 0.8 1 1.2 1.4];
 S=[]; 
 for SNR=[snr*diag(eye(M,M))']
           sigma_n = 1*10^(-(SNR)/10);
           S1 = (randn(1,K) + 1j*randn(1,K))/sqrt(2)/(sqrt(sigma_n));
           S=[S;S1];
end 

% S4=(1*(randn(1,K) + 1j*randn(1,K))/sqrt(2))/(sqrt(1*10^(-(snr-0)/10)));%
% S=[S;S4];% 
  
  
  
% Fs = 100;      % 采样频率
% t =0:1/Fs:(K-1)*1/Fs;   % 时间向量
% S1=exp(2*pi*1j*(10*t))/(sqrt(1*10^(-(SNR)/10)));%+0.5*exp(2*pi*1j*50*t)
% S2=exp(2*pi*1j*(30*t))/(sqrt(1*10^(-(SNR)/10)));%exp(j*pi/5)*+0.5*exp(2*pi*1j*40*t)
% S3=exp(2*pi*1j*(40*t))/(sqrt(1*10^(-(SNR-10)/10)));%exp(j*pi/5)*+0.5*exp(2*pi*1j*40*t)
% S=[S1;S2;S3];
%非均匀噪音% 

       for t1=1:N
   
            if rem(t1,3)==0
                newvar(t1)=1;
            elseif rem(t1,3)==1
                newvar(t1)=0.7;
            elseif rem(t1,3)==2
                newvar(t1)=1.3;
            end
       end
  
        for t=1:N
            Z_nonuniform(t,:) = sqrt(1/2)*newvar(t)*(randn(1,K) + 1j*randn(1,K));
        end




%banded noise
 pq = [-(N-1):(N-1)];
 pq = hankel(pq);
 pq = pq(1:N,1:N);
 pq = fliplr(pq);
 alphfa = 0.5;
 
Rn = ((alphfa).^abs(pq)).*exp(1j*pi*pq/2); Rnq = sqrtm(Rn);
Z_band = Rnq*(randn(N,K)+1j*randn(N,K))/sqrt(2);
%%%%% 白噪音
Z_w = sqrt(1/2)*(randn(N,K) + 1j*randn(N,K));
X1 = A*S+Z_nonuniform*1+Z_band*0;%+Z_band*0.3

        Rxx=X1*X1'/K;
        
        
        [EV,D]=eig(Rxx);                   %特征值分解
        EVA=diag(D)';                      %将特征值矩阵对角线提取并转为一行
        EVA=fliplr(EVA);
        
        a=zeros(5,1);
        d=min(N,K);
        
               
%         [m_estimated,gap1]=coefficient_derivation_5(EVA,m,snr,n,k,0.9);
%         if  m_estimated==m
%             coefficient_derivation_2_true_times=coefficient_derivation_2_true_times+1;
%             
%         end
% 
%         pro_proposed(snr-start+1)=coefficient_derivation_2_true_times/times;

%         [m_estimated]=gde(Rxx,n,k);
%         if  m_estimated==m
%             rmse_gde_true_times=rmse_gde_true_times+1;
%             
%         end
% 
%         pro_gde(ii)=rmse_gde_true_times/times;       
% %         
%         
%         [m_estimated]=rmse_ISSM(Rxx,X1,n,k);
%         [m_estimated]=ESP(Rxx,EV,D,n,k);
%         if  m_estimated==m
%             rmse_mdl_true_times=rmse_mdl_true_times+1;
%             
%         end
% 
%         pro_SSM(ii)=rmse_mdl_true_times/times;        
% 
% 
        [m_estimated]=self_load_temp(EVA,n,k);
        if  m_estimated==m
            rmse_self_load_true_times=rmse_self_load_true_times+1;
            
        end

        pro_SL(ii)=rmse_self_load_true_times/times;   
% 
%         [m_estimated]=invariant_self_load_temp(EVA,n,k,3.8);
%         if  m_estimated==m
%             rmse_in_self_load_true_times=rmse_in_self_load_true_times+1;
%             
%         end
% 
%         pro_in_SL(ii)=rmse_in_self_load_true_times/times;   
% 
% 
% %         m_estimated=self_load_non(EVA,n,k);
% %         if  m_estimated==m
% %             rmse_ls_RMT_true_times=rmse_ls_RMT_true_times+1;
% %             
% %         end
% %         
% %         pro_SLN(snr-start+1)=rmse_ls_RMT_true_times/times;
% %         
% %         
% %         [num_heur,num_test]=rmse_ls_paper(EVA,m,snr,n,k);
% %         if  num_heur==m
% %             rmse_ls_heur_true_times=rmse_ls_heur_true_times+1;   
% %        end
% % %         if  num_test==m
% % %             rmse_ls_test_true_times=rmse_ls_test_true_times+1;   
% % %        end        
% %         pro_heur(ii)=rmse_ls_heur_true_times/times;
% % %         pro_test(snr-start+1)=rmse_ls_test_true_times/times;
% % % %         
% % % %         
% % % %         
%         m_estimated=rmse_ls_mdl(EVA,m,snr,n,k);
%         if  m_estimated==m
%             rmse_ls_mdl_true_times=rmse_ls_mdl_true_times+1;
%             
%         end
% %         
%          pro_LSMDL(ii)=rmse_ls_mdl_true_times/times;
         
    end
    ii=ii+1;
end
snr=start:1:stop;
% h=plot(snr,pro_proposed,"-rs",'Linewidth',2);
% hold on;
h1=plot(snr,pro_SL,"-bS",'Linewidth',2);
hold on;
% h1=plot(snr,pro_in_SL,"-gS",'Linewidth',2);
% hold on
% h=plot(snr,pro_LSMDL,"-m^",'Linewidth',2);
% hold on;
% % % h2=plot(snr,pro_SLN,"-g+",'Linewidth',2);
% % % hold on;
% h1=plot(snr,pro_SSM,"-k*",'Linewidth',2);
% hold on;
% h4=plot(snr,pro_heur,"-gv",'Linewidth',2);
% hold on;
% % h5=plot(snr,pro_test,"-m^",'Linewidth',2);
% % hold on;
% h6=plot(snr,pro_gde,"-ro",'Linewidth',2);
% hold on;
% %
legend('SL','SSM','gde');
xlabel('SNR','FontSize',14);
ylabel('Probability of Correct Detection','FontSize',14);
set(gca, 'XTick',[start:stop],'fontsize',12);

grid on;hold on;