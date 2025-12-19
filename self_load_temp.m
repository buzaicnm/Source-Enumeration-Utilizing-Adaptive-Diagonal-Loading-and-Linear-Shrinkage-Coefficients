function[result]=self_load_temp(EVA,n,k)



N = n;               % 阵元个数        

K =k;             % 快拍数
%  c=max(N/K,1/N);
 c=N/K;   
    d=min(N,K);
    for k=1:N
        load(k)=((EVA(k:N)*EVA(k:N)')-((sum(EVA(k:N)))^2)*((1+c)/(N-k+1)))/((N-k+1)*((1+c)/(N-k+1))-1);
        
        %
        load_EVA(k)=(-2*sum(EVA(k:N))+sqrt((2*sum(EVA(k:N)))^2+4*(N-k+1)*load(k)))/(2*(N-k+1));
    end
    %  EVA=EVA+load_EVA(35);
    %  (N-49)*(EVA(50:N)*EVA(50:N)')/(sum(EVA(50:N)))^2
    
    num_ber=[1:1:n];
    for t=1:length(num_ber)
        N_EVA=EVA+load_EVA(num_ber(t));
        a=zeros(5,1);
        d=min(N,K);
        
        
        
        for k=0:N-1
            a(k+1)=(N_EVA(1,k+1:N)*N_EVA(1,k+1:N)'+(sum(N_EVA(1,k+1:N)))^2)/...
                ((K+1)*((N_EVA(1,k+1:N)*N_EVA(1,k+1:N)')-1/(N-k)*(sum(N_EVA(1,k+1:N)))^2));
            a(k+1)=min(a(k+1),1);
        end  
%         for select=1:N
%             if a(select)==1
%                 break
%             end
%         end
        
        if t<3
            p=0;
        elseif t==3 || t>3
            ii=1;
            dif=zeros();
            for i=2:t-1
                dif(ii)=a(i)-a(i-1)-(a(t)-a(t-1));
                ii=ii+1;
            end
            Delta_v = (a(t)-a(t-1))-(a(t+1)-a(t));
            [dif_l,p]=max(dif);
            if max(dif)<Delta_v
                p=0;
            else
                p=t-2;
                
            end
            
        end
        position(t)=p;
        if position(t)~=0
            break
        end
    end

   result=position(t);

