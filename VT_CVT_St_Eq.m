function Main()
clc, clear, format shortg, close all, format compact
dt = 1e-5; tend =0.2; tf = 0.115; t = [0:dt:tend]; tc1 = 10.135;
f = 50; W = 2*pi*f;
I=sqrt(-1);
SnTr = 200e6;
Unp = 20000*sqrt(2/3);
Uns = 100*sqrt(2/3);
Teta = -pi/2*0;
Mode = 2; % 0:RL   1:VT   2:CVT
knee = 0.5;
%NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
C1 = 4210*10^-12; C2 = 80000*10^-12; Rcomp = 650; Lcomp = 107;
Rt = 4250; Lt = 13; Lm = 177820; Rfsc = 177700;
LmSat0 = Lm;
LmSat1 = 100;
% For Rfsc, 177700 should be used instead of 177700/194^2, Because all variables are moved to Transformer high voltage side for calculation.
% Uinom  = Unp/InternalCircuitRatio;

fig1   = figure; fig1.WindowState = 'maximized'; %set(f,'MenuBar', 'none');
% fig2   = figure; %fig.WindowState = 'maximized'; %set(f,'MenuBar', 'none');
%NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
for(j=1:3)
    Lm  = LmSat0;
    phi = [];
    if j==1, j2 = 0; elseif j==2, j2 = -1; elseif j==3, j2 = 1; end
    Colors=[65,105,225; 184,71,0; 218,165,32] / 255;
    UVs = 200000;
    Vs = UVs*sin(2*pi*f.*t + pi/2 + j2*2*pi/3 + Teta);
    for(i=tf/dt+1 : dt/dt : tc1/dt)
        Vs(round(i)) = 0;
    end
    Vsdot(1) = Vs(1);
    for(i=2:numel(t))
        Vsdot(i) = (Vs(i) - Vs(i-1))/dt;
    end
%     for(i=1:numel(t))
%         Vsdot(i) = 2*pi*f * Unp*cos(2*pi*f*t(i)+pi/2+j2*2*pi/3);
%         if(t(i)>tf && t(i)<tc1)
%             Vsdot(i) = 0;
%         end
%     end
    first_change_in_phi = 0;
    fprintf("__________________________________\n_______________________ Phase #%d\n",j)
    %MMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMM
    if (Mode==0) % Simple LR Model
        Lm = Lt;
        for(LR=1)
            InternalCircuitRatio = 1;
            InternalTrRatio = Unp/Uns;
            Rbp = Uns*Uns*3/2/80*InternalTrRatio*InternalTrRatio;
            Rfsc = 1/(1/Rfsc+1/Rbp*0);
            Rt = 42.50; Lt = 13;
            phib  = Unp/(2*pi*f);
            phi   =  j2*2*pi/3
            ILm   = (Rt*Unp*cos(phi) + 2*f*Lt*pi*Unp*sin(phi))/(4*f^2*Lt^2*pi^2 + Rt^2);
            X     = [ILm(1)]
            Vo    = Rfsc*[X(1)];
            phi   = Lm * ILm(1);
            arX   = X';
            for(i=2:dt/dt:tend/dt+1)
                [A,B,C,D] = ABCD_Calc_RL(Rt, Lt, Rfsc, Lm, f);
                U      = [Vs(i)];
                Xdot   = A*X + B*U ;
                X2     = X + Xdot*dt;
                Vo(i)  = C*X + D*U;
                X      = X2;
                phi(i) = Lm * X(1);
                arX(i,:) = X';
            end
            Vo_final = Vo;
        end
        %MMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMM   
    elseif(Mode==1) % VT Model
% C1 = 4210*10^-12; C2 = 80000*10^-12; Rcomp = 650; Lcomp = 107;
% Rt = 42.50; Lt = 13; Lm = 17.7820; Rfsc = 177.700;
       for(VT=1)
           InternalCircuitRatio = abs((1.5*pi*sqrt(f^2*Lm^2*Rfsc^2))/(4*f^2*Lm*Lt*pi^2 - Rfsc*Rt - 2*sqrt(-1)*f*pi*(Lt*Rfsc + Lm*(Rfsc + Rt))));
           InternalTrRatio = Unp/Uns;
           Rbp = Uns*Uns*3/2/80*InternalTrRatio*InternalTrRatio;
%            Rfsc = 1/(1/Rfsc+1/Rbp*1);
           
           InternalCircuitRatio = 1;
           InternalTrRatio = Unp/Uns;
           UnpTr = UVs/InternalCircuitRatio;
           phib  = UnpTr/(2*pi*f);
           phi   =  j2*2*pi/3 + Teta
            
%             ILc   = imag((exp(I*(phi+pi/2))*Unp)/(Rt+1/(1/Rfsc-I/(Lm*W))+I*Lt*W));
%             ILm   = imag((exp(I*phi)*Rfsc*Unp)/(-I*Rfsc*Rt+(Lm+Lt)*Rfsc*W+Lm*W*(Rt+I*Lt*W)));
%             ILc   = (UVs*((Lm^2*Rfsc*W^2+Rt*(Rfsc^2+Lm^2*W^2))*cos(phi)+W*(Lm*Rfsc^2+Lt*(Rfsc^2+Lm^2*W^2))*sin(phi)))/...
%                 (2*Lm^2*Rt*Rfsc*W^2+Rt^2*(Rfsc^2+Lm^2*W^2)+W^2*(2*Lt*Lm*Rfsc^2+Lm^2*Rfsc^2+Lt^2*(Rfsc^2+Lm^2*W^2)));
%             ILm   = (Rfsc*UVs*((Rt*Rfsc-Lt*Lm*W^2)*cos(phi)+(Lt*Rfsc+Lm*(Rt+Rfsc))*W*sin(phi)))/...
%                 (2*Lm^2*Rt*Rfsc*W^2+Rt^2*(Rfsc^2+Lm^2*W^2)+W^2*(2*Lt*Lm*Rfsc^2+Lm^2*Rfsc^2+Lt^2*(Rfsc^2+Lm^2*W^2)));
            ILc = (UVs*(Rfsc^2*Rt+Lm^2*(Rfsc+Rt)*W^2)*cos(phi)+Unp*W*((Lm+Lt)*Rfsc^2+Lm^2*Lt*W^2)*sin(phi))/(2*Lm^2*Rfsc*Rt*W^2+Lm^2*W^2*(Rt^2+Lt^2*W^2)+Rfsc^2*(Rt^2+(Lm+Lt)^2*W^2))
            ILm = (Rfsc*UVs*((Rfsc*Rt-Lm*Lt*W^2)*cos(phi)+(Lt*Rfsc+Lm*(Rfsc+Rt))*W*sin(phi)))/(2*Lm^2*Rfsc*Rt*W^2+Lm^2*W^2*(Rt^2+Lt^2*W^2)+Rfsc^2*(Rt^2+(Lm+Lt)^2*W^2))

            X     = [ILc(1); ILm(1)]
            Vo    = Rfsc*[X(1)-X(2)];
            phi   = Lm * ILm(1);
            arX   = X';
            arLm  = Lm;
            for(i=2:dt/dt:tend/dt+1)
                [A,B,C,D] = ABCD_Calc_VT(Rt, Lt, Rfsc, Lm, f);
                U      = [Vs(i)];
                Xdot   = A*X + B*U;
                X2     = X + Xdot*dt;
                Vo(i)  = C*X +D*U;
                X      = X2;
                phi(i) = phi(i-1) + Vo(i)*dt;
                if((abs(phi(1)/phib)-knee)*(abs(phi(i)/phib)-knee)<0 && first_change_in_phi==0)
                    first_change_in_phi = 1
                end
                if(abs(phi(i)/phib)>knee && first_change_in_phi==1)
                    Lm=LmSat1;
                else
                    Lm=LmSat0;
                end
                arX(i,:) = X';
                arLm(i) = Lm;
            end
            Vo_final = Vo/InternalTrRatio;
        end
        %MMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMM
    else % CVT Model
        for(CVT=1)
            InternalCircuitRatio = sqrt(4*f^2*pi^2*(Lm*(-1 + 4*(C1 + C2)*f^2*(Lcomp + Lt)*pi^2) - (C1 + C2)*Rfsc*(Rcomp + Rt))^2 + (Rfsc - 4*(C1 + C2)*f^2*pi^2*((Lcomp + Lt)*Rfsc + Lm*(Rcomp + Rfsc + Rt)))^2)/(4*C1*f^2*Lm*pi^2*Rfsc);
            InternalTrRatio = Unp/InternalCircuitRatio/Uns;
            Rbp = Uns*Uns*3/2/80*InternalTrRatio*InternalTrRatio;
%             Rfsc = 1/(1/Rfsc+1/Rbp);
            
            UnpTr  = UVs/InternalCircuitRatio;
            phib   = UnpTr/(2*pi*f);
           
            phi =  j2*2*pi/3 + Teta
            
            Vc2(1) = abs(UVs/          (1+(C2-I/(W*(Rcomp+Rt+I*(Lcomp+Lt)*W+(Lm*Rfsc*W)/(-I*Rfsc+Lm*W))))/C1))*...
                sin(phi+pi/2+angle(UVs/(1+(C2-I/(W*(Rcomp+Rt+I*(Lcomp+Lt)*W+(Lm*Rfsc*W)/(-I*Rfsc+Lm*W))))/C1)));
            ILc(1) = abs(UVs/          ((Rcomp+Rt+1/(1/Rfsc-I/(Lm*W))+I*(Lcomp+Lt)*W)*(1-(I*(I*C2*W+1/(Rcomp+Rt+1/(1/Rfsc-I/(Lm*W))+I*(Lcomp+Lt)*W)))/(C1*W))))*...
                sin(phi+pi/2+angle(UVs/((Rcomp+Rt+1/(1/Rfsc-I/(Lm*W))+I*(Lcomp+Lt)*W)*(1-(I*(I*C2*W+1/(Rcomp+Rt+1/(1/Rfsc-I/(Lm*W))+I*(Lcomp+Lt)*W)))/(C1*W)))));
            ILm(1) = abs(UVs/          ((Rcomp+Rt+1/(1/Rfsc-I/(Lm*W))+I*(Lcomp+Lt)*W)*(1+(I*Lm*W)/Rfsc)*(1-(I*(I*C2*W+1/(Rcomp+Rt+1/(1/Rfsc-I/(Lm*W))+I*(Lcomp+Lt)*W)))/(C1*W))))*...
                sin(phi+pi/2+angle(UVs/((Rcomp+Rt+1/(1/Rfsc-I/(Lm*W))+I*(Lcomp+Lt)*W)*(1+(I*Lm*W)/Rfsc)*(1-(I*(I*C2*W+1/(Rcomp+Rt+1/(1/Rfsc-I/(Lm*W))+I*(Lcomp+Lt)*W)))/(C1*W)))));
            
VmagS1 = UVs;
phiV = phi - pi/2*0 + Teta;
% Vc2 = (C1 * UVs * W * (W * ((C1 + C2) * Lcomp^2 * W^2 * (Rfsc^2 + Lm^2 * W^2) + ...
%         Lm * Rfsc^2 * (-1 + 2 * (C1 + C2) * Lt * W^2) + ...
%         Rfsc^2 * ((C1 + C2) * (Rcomp + Rt)^2 + Lt * (-1 + (C1 + C2) * Lt * W^2)) + ...
%         Lm^2 * W^2 * ((C1 + C2) * (Rcomp + Rfsc + Rt)^2 + Lt * (-1 + (C1 + C2) * Lt * W^2)) + ...
%         Lcomp * (Lm^2 * W^2 * (-1 + 2 * (C1 + C2) * Lt * W^2) + ...
%         Rfsc^2 * (-1 + 2 * (C1 + C2) * (Lm + Lt) * W^2))) * cos(phi) - ...
%         1 * (Rfsc^2 * (Rcomp + Rt) + Lm^2 * (Rcomp + Rfsc + Rt) * W^2) * sin(phi))) / ...
%         (2 * (C1 + C2)^2 * Lm^2 * Rfsc * (Rcomp + Rt) * W^4 + Lm^2 * W^2 * ...
%         (1 + (C1 + C2) * W^2 * (-2 * Lcomp - 2 * Lt + (C1 + C2) * (Rcomp + Rt)^2 + ...
%         (C1 + C2) * (Lcomp + Lt)^2 * W^2)) + Rfsc^2 * (1 + ...
%         (C1 + C2) * W^2 * (-2 * Lcomp - 2 * Lm - 2 * Lt + (C1 + C2) * (Rcomp + Rt)^2 + ...
%         (C1 + C2) * (Lcomp + Lm + Lt)^2 * W^2)));
% 
% ILc = (C1 * UVs * W * ((C1 + C2) * W * (Rfsc^2 * (Rcomp + Rt) + Lm^2 * (Rcomp + Rfsc + Rt) * W^2) * cos(phi) + ...
%         (Lm^2 * W^2 * (-1 + (C1 + C2) * (Lcomp + Lt) * W^2) + Rfsc^2 * (-1 + (C1 + C2) * (Lcomp + Lm + Lt) * W^2))) * sin(phi)) / ...
%         (2 * (C1 + C2)^2 * Lm^2 * Rfsc * (Rcomp + Rt) * W^4 + Lm^2 * W^2 * ...
%         (1 + (C1 + C2) * W^2 * (-2 * Lcomp - 2 * Lt + (C1 + C2) * (Rcomp + Rt)^2 + ...
%         (C1 + C2) * (Lcomp + Lt)^2 * W^2)) + Rfsc^2 * (1 + ...
%         (C1 + C2) * W^2 * (-2 * Lcomp - 2 * Lm - 2 * Lt + (C1 + C2) * (Rcomp + Rt)^2 + ...
%         (C1 + C2) * (Lcomp + Lm + Lt)^2 * W^2)))
%     
%     (C1 + C2) * W * (Rfsc^2 * (Rcomp + Rt) + Lm^2 * (Rcomp + Rfsc + Rt) * W^2) * cos(phi)
%     
%     (Lm^2 * W^2 * (-1 + (C1 + C2) * (Lcomp + Lt) * W^2) + Rfsc^2 * (-1 + (C1 + C2) * (Lcomp + Lm + Lt) * W^2)) * sin(phi)
%     
%     (C1 * UVs * W * ((C1 + C2) * W * (Rfsc^2 * (Rcomp + Rt) + Lm^2 * (Rcomp + Rfsc + Rt) * W^2) * cos(phi) + ...
%         (Lm^2 * W^2 * (-1 + (C1 + C2) * (Lcomp + Lt) * W^2) + Rfsc^2 * (-1 + (C1 + C2) * (Lcomp + Lm + Lt) * W^2))) * sin(phi))
%     
%     (2 * (C1 + C2)^2 * Lm^2 * Rfsc * (Rcomp + Rt) * W^4 + Lm^2 * W^2 * ...
%         (1 + (C1 + C2) * W^2 * (-2 * Lcomp - 2 * Lt + (C1 + C2) * (Rcomp + Rt)^2 + ...
%         (C1 + C2) * (Lcomp + Lt)^2 * W^2)) + Rfsc^2 * (1 + ...
%         (C1 + C2) * W^2 * (-2 * Lcomp - 2 * Lm - 2 * Lt + (C1 + C2) * (Rcomp + Rt)^2 + ...
%         (C1 + C2) * (Lcomp + Lm + Lt)^2 * W^2)))
% 
% ILm = (C1 * Rfsc * UVs * W * (W * (Lm + (C1 + C2) * Rfsc * (Rcomp + Rt) - (C1 + C2) * Lm * (Lcomp + Lt) * W^2) * ...
%         cos(phi) + (-Rfsc + (C1 + C2) * ((Lcomp + Lt) * Rfsc + Lm * (Rcomp + Rfsc + Rt)) * W^2) * sin(phi))) / ...
%         (2 * (C1 + C2)^2 * Lm^2 * Rfsc * (Rcomp + Rt) * W^4 + Lm^2 * W^2 * (1 + ...
%         (C1 + C2) * W^2 * (-2 * Lcomp - 2 * Lt + (C1 + C2) * (Rcomp + Rt)^2 + ...
%         (C1 + C2) * (Lcomp + Lt)^2 * W^2)) + Rfsc^2 * (1 + ...
%         (C1 + C2) * W^2 * (-2 * Lcomp - 2 * Lm - 2 * Lt + (C1 + C2) * (Rcomp + Rt)^2 + ...
%         (C1 + C2) * (Lcomp + Lm + Lt)^2 * W^2)));
            
            
            Vo     = [UnpTr*sin(pi/2+j2*2*pi/3)]/InternalTrRatio
            X      = [Vc2(1); ILc(1); ILm(1)]
            phi    = Lm*ILm(1);
            arX    = X';
            arLm   = Lm;
            
            for(i=2:dt/dt:tend/dt+1)
                [A,B,C,D] = ABCD_Calc_CVT(C1, C2, Rcomp, Lcomp, Rt, Lt, Rfsc, Lm, f);
                U      = [Vsdot(i)];
                Xdot   = A*X + B*U;
                X2     = X + Xdot*dt;
                Vo(i)  = (C*X2 +D*U)/InternalTrRatio;
                [i; Vs(i); U; X; Vo(i) ];
                X      = X2;
                phi(i) = phi(i-1) + Vo(i)*InternalTrRatio*dt;
                if((abs(phi(1)/phib)-knee)*(abs(phi(i)/phib)-knee)<0 && first_change_in_phi==0)
                    first_change_in_phi = 1;
                end
                if(abs(phi(i)/phib)>knee && first_change_in_phi==1)
                    Lm=LmSat1;
                else
                    Lm=LmSat0;
                end
                arX(i,:) = X';
                arLm(i) = Lm;
            end
            Vo_final = Vo/1;
        end
    end
    %MMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMM
    for(plt=1)
        if(Mode==1)
            rSubplot = 2;
        else
            rSubplot = 3;
        end
        x1 = 0.0;
        x2 = tend;
        t2 = t([1:numel(Vo_final)]);
        figure(fig1);
        subplot(rSubplot,2,1)
        plot(t2,Vo_final, 'Linewidth', 2, 'Color', Colors(j,:))
        ylabel('Vo')
        xlim([x1,x2])
        hold on; grid on
        subplot(rSubplot,2,3)
        hold on; grid on
        plot(t2,phi/phib, 'Linewidth', 2, 'Color', Colors(j,:))
        %         plot(t2,arLm/15e4+j/10, '--', 'Linewidth', 0.3, 'Color', Colors(j,:))
        ylabel('phi / phib')
        
        xlim([x1,x2])
        %         figure(fig2);
        subplot(rSubplot,2,2)
        hold on;
        plot(t2,arX(:,1), 'Linewidth', 2, 'Color', Colors(j,:))
        ylabel('X1')
        xlim([x1,x2])
        grid on
        if(Mode>0)
            subplot(rSubplot,2,4)
            hold on;
            plot(t2,arX(:,2), 'Linewidth', 2, 'Color', Colors(j,:))
            ylabel('X2')
            xlim([x1,x2])
            grid on
        end
        if(Mode==2)
            subplot(rSubplot,2,6)
            hold on;
            plot(t2,arX(:,3), 'Linewidth', 2, 'Color', Colors(j,:))
            ylabel('X3')
            xlim([x1,x2])
            grid on
            
            subplot(rSubplot,2,5)
            hold on;
            plot(t2(1:numel(t2)-1), Vsdot(1:numel(t2)-1), 'Linewidth', 2, 'Color', Colors(j,:))
            ylabel('Vs or Vsdot')
            xlim([x1,x2])
            grid on
        end
    end
end

function [A,B,C,D] = ABCD_Calc_RL(Rt, Lt, Rfsc, Lm, f)
a11 = -(Rt)/Lt;
b1 = 1/Lt;
c1 = Rfsc;
d1 = 0;

A = [a11];
B = [b1];
C = [c1];
D = [d1];
function [A,B,C,D] = ABCD_Calc_VT(Rt, Lt, Rfsc, Lm, f)
a11 = -(Rfsc + Rt)/Lt;
a12 = Rfsc/Lt;
a21 = Rfsc/Lm;
a22 = -Rfsc/Lm;

b1 = 1/Lt;
b2 = 0;

c1 = Rfsc;
c2 = -Rfsc;

d1 = 0;

A = [a11, a12; a21, a22];
B = [b1; b2];
C = [c1, c2];
D = [d1];
function [A,B,C,D] = ABCD_Calc_CVT(C1, C2, Rcomp, Lcomp, Rt, Lt, Rfsc, Lm, f)
a11 = 0;
a12 = -1/(C1+C2);
a13 = 0;
a21 = 1/(Lcomp + Lt);
a22 = -((Rcomp + Rfsc + Rt)/(Lcomp + Lt));
a23 = Rfsc/(Lcomp + Lt);
a31 = 0;
a32 = Rfsc/Lm;
a33 = -(Rfsc/Lm);

b1 = C1/(C1 + C2);
b2 = 0;
b3 = 0;

c1 = 0;
c2 = Rfsc;
c3 = -Rfsc;

d1 = 0;

A = [a11, a12, a13; a21, a22, a23; a31, a32, a33];
B = [b1; b2; b3];
C = [c1, c2, c3];
D = [d1];

