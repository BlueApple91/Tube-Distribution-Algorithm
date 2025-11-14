classdef TubeDist
    properties (Access = public)
        di                      %di
        do                      %do
        Pt                                     %Pt
        PR                                     %TubePitchRatio
        Nd                                     %NumberTubeCenterline
        TubeAngle
        Np
        wp
        SLD
        nDecRow
        MirrorDecRow         
        BCR
%         DiameterRatio
        Precision     
        BaffleRemoveRow
    end
    
    properties (Access = public)
        Dotl
        Ptx
        Pty
        xs
        ys
        ys_unique
        ys_unique_abs
        Ds 
        Cl
        Nt
        Nt_row
        Nrow
        BCRindx

        Nrow_w_up
        Nrow_w_down            

        Nt_w_up   
        Nt_w_down       
        Nt_c
        Nrow_c          
    end

    methods
        function TD = TubeDist(Inputs)
            TD.di = Inputs.TubeInnerDiameter;
            TD.do = Inputs.TubeOuterDiameter;
            TD.PR = Inputs.TubePitchRatio;
            TD.Pt = TD.do*TD.PR;
            TD.Nd = Inputs.NumberTubeCenterline;
            TD.TubeAngle = Inputs.TubeAngle;
            TD.wp = Inputs.WidthPasses;
            TD.BCR = Inputs.BCR;
            
            if TD.TubeAngle == 90
                TD.TubeAngle = 0; 
            end

            TD.BaffleRemoveRow = Inputs.BaffleRemoveRow;

%             TD.DiameterRatio = Inputs.DiameterRatio;
            TD.Precision = Inputs.Precision;
            
            TD.nDecRow = Inputs.nDecRow;
            TD.MirrorDecRow = Inputs.MirrorDecRow;
            TD.Np = Inputs.Np;
            TD.SLD = Inputs.StripLineDirection;

            if TD.Np == 1
                TD = TD.Distribution_Np1;
            elseif TD.Np==2 && strcmp(TD.SLD,"par")
                TD = TD.Distribution_Np2_par();
            elseif TD.Np==2 && strcmp(TD.SLD,"nor")
                TD = TD.Distribution_Np2_nor();
            elseif TD.Np == 4
                TD = TD.Distribution_Np4();
            end
            TD = TD.BundleProperties();

            TD = TD.BaffleCut();

            if TD.nDecRow ~=0
                TD = TD.DecreaseRow();
            end
            TD = TD.BundleProperties();

            if TD.BaffleRemoveRow && TD.TubeAngle ~= 0
                TD = TD.BRR();
                TD = TD.BundleProperties();
            end

        end
        
        function VisulationTubeBundle(TD)  
            [xd, yd] = TD.Circle(0,0,TD.Ds/2,200);    % Shell Inner Diameter
            [x, y] = TD.Circle(0,0,TD.Dotl/2,150);   % Tube Bundle  

            hy = TD.Ds/2-TD.Ds*TD.BCR;
            hx = (0.25*TD.Ds^2-hy^2)^0.5;


            figure('color',[1,1,1])
            plot(xd,yd,'k','linewidth',1.5)
            grid on
            xlabel("X Ekseni, m")
            ylabel("Y Ekseni, m")
            hold on
            plot(x,y,'--k','linewidth',1.0)
            for i =1:length(TD.xs)
                [xa, ya] = TD.Circle(TD.xs(i),TD.ys(i),TD.di/2,50);
                plot(xa,ya,'k','linewidth',1.0)
                [xa, ya] = TD.Circle(TD.xs(i),TD.ys(i),TD.do/2,50);
                plot(xa,ya,'k','linewidth',1.0)             
            end
            plot([-hx,hx],[hy,hy],'k','linewidth',1.5)
            plot([-hx,hx],-[hy,hy],'k','linewidth',1.5)
%             title("Tube Bundle Profile")
            set(gca,'fontsize',23)
            axis equal
        end        
    end
    
    methods (Access = private)
        function TD = Distribution_Np1(TD)   
            if TD.TubeAngle==0 || TD.TubeAngle==30
                TD.Ptx = TD.Pt;
            else
                TD.Ptx = (2*TD.Pt^2-2*TD.Pt^2*cosd(2*TD.TubeAngle))^0.5;
            end
            TD.Dotl = (TD.Nd-1)*TD.Ptx + TD.do; 
            xs0 = linspace(-(TD.Nd-1)/2*TD.Ptx,(TD.Nd-1)/2*TD.Ptx,TD.Nd);
            xs1 = xs0 - TD.Pt*sin(TD.TubeAngle*pi/180);
            TD.xs = xs0;
            TD.ys = zeros(1,TD.Nd);
            TD.Pty = TD.Pt*cosd(TD.TubeAngle);
            ny = ceil((TD.Dotl-TD.do)/(2*TD.Pty));
            for i =1:ny
                TD.ys = [TD.ys,ones(1,TD.Nd)*(i)*TD.Pty,-ones(1,TD.Nd)*(i)*TD.Pty]; 
                if rem(i,2) == 1
                    TD.xs = [TD.xs, xs1, xs1]; 
                else
                    TD.xs = [TD.xs, xs0, xs0]; 
                end
            end
            
            exclude = [];  % silineceklerin indexi, Demet cemberi disinda kalanlar
            for i =1:length(TD.xs)
                a = ((TD.xs(i))^2+(TD.ys(i))^2)^0.5+TD.do/2;
                b = (1+TD.Precision)*TD.Dotl/2;
                if  a >= b % Demet cemberi disinda kalanlar
                    exclude=[exclude,i]; 
                end
            end
            TD.xs(exclude)=[]; % sınırı geçenler silindi
            TD.ys(exclude)=[]; % sınırı geçenler silindi 
            TD.Nt = length(TD.xs);
            TD.Cl = (27.5*TD.Dotl + 44.5)/1e3; 
            TD.Ds = TD.Dotl + TD.Cl;
        end  



        function TD = Distribution_Np2_nor(TD) 


            if TD.TubeAngle==0 || TD.TubeAngle==30
                TD.Ptx = TD.Pt;
            else
                TD.Ptx = (2*TD.Pt^2-2*TD.Pt^2*cos(2*TD.TubeAngle/180*pi))^0.5;
            end
            TD.Pty = TD.Pt*cos(TD.TubeAngle*pi/180);      
            d1 = (TD.wp+TD.do)/2;
            d2 = ((TD.Nd-1)*TD.Ptx+TD.do)/2;
            TD.Dotl = 2*(d1^2+d2^2)^0.5;

            xs0 = linspace(-(TD.Nd-1)*TD.Ptx/2,(TD.Nd-1)*TD.Ptx/2,TD.Nd);
            xs1 = xs0 - TD.Pt*sin(TD.TubeAngle*pi/180);
            TD.xs = [xs0,xs0];
            TD.ys = [ones(1,TD.Nd)*(TD.do+TD.wp)/2,-ones(1,TD.Nd)*(TD.do+TD.wp)/2];
            ny = ceil((TD.Dotl-TD.do-TD.wp/2)/(2*TD.Pty));
            for i =1:ny
                TD.ys = [TD.ys,ones(1,TD.Nd)*i*TD.Pty+TD.wp/2+TD.do/2,-(ones(1,TD.Nd)*i*TD.Pty+TD.wp/2+TD.do/2)];
                if rem(i,2) == 1
                    TD.xs = [TD.xs, xs1, xs1];
                else
                    TD.xs = [TD.xs, xs0, xs0]; 
                end
            end
% 
%             TD.xs=[TD.xs,-TD.xs];
%             TD.ys=[TD.ys,TD.ys];
            
            exclude = [];  % silineceklerin indexi, Demet cemberi disinda kalanlar
            for i = 1:length(TD.xs)
                a = ((TD.xs(i))^2+(TD.ys(i))^2)^0.5+TD.do/2;
                b = (1+TD.Precision)*TD.Dotl/2;
                if  a >= b % Demet cemberi disinda kalanlar
                    exclude=[exclude,i]; 
                end
            end
            TD.xs(exclude)=[]; % sınırı geçenler silindi
            TD.ys(exclude)=[]; % sınırı geçenler silindi 
            TD.Nt = length(TD.xs);
            TD.Cl = (27.5*TD.Dotl + 44.5)/1e3; 
            TD.Ds = TD.Dotl + TD.Cl;        

        end


        function TD = Distribution_Np2_par(TD) 
            if rem(TD.Nd,2)==1
                TD.Nd=TD.Nd+1;
            end
            if TD.TubeAngle == 0 || TD.TubeAngle == 30
                TD.Ptx = TD.Pt;
            else
                TD.Ptx = (2*TD.Pt^2-2*TD.Pt^2*cos(2*TD.TubeAngle/180*pi))^0.5;  
            end
            TD.Dotl = 2*(TD.wp/2+TD.do+(TD.Nd/2-1)*TD.Ptx); 
            xs0 = linspace(-(TD.Nd/2-1)*TD.Ptx-(TD.wp+TD.do)/2,-(TD.wp+TD.do)/2,TD.Nd/2);
            TD.ys = zeros(1,TD.Nd/2);                
            xs1 = xs0 - TD.Pt*sin(TD.TubeAngle*pi/180);
            TD.xs = xs0;
            TD.Pty = TD.Pt*cos(TD.TubeAngle*pi/180);
            ny = ceil((TD.Dotl-TD.do-TD.wp/2)/(2*TD.Pty));
            for i = 1:ny
                TD.ys = [TD.ys,ones(1,TD.Nd/2)*i*TD.Pty,-ones(1,TD.Nd/2)*i*TD.Pty]; %#ok<*AGROW> 
                if rem(i,2) == 1
                    TD.xs = [TD.xs, xs1, xs1];
                else
                    TD.xs = [TD.xs, xs0, xs0];   
                end
            end
            TD.xs=[TD.xs,-TD.xs];
            TD.ys=[TD.ys,TD.ys];
            
            exclude = [];  % silineceklerin indexi, Demet cemberi disinda kalanlar
            for i =1:length(TD.xs)
                a = ((TD.xs(i))^2+(TD.ys(i))^2)^0.5+TD.do/2;
                b = (1+TD.Precision)*TD.Dotl/2;
                if  a >= b % Demet cemberi disinda kalanlar
                    exclude=[exclude,i]; 
                end
            end
            TD.xs(exclude)=[]; % sınırı geçenler silindi
            TD.ys(exclude)=[]; % sınırı geçenler silindi 
            TD.Nt = length(TD.xs);
            TD.Cl = (27.5*TD.Dotl + 44.5)/1e3; 
            TD.Ds = TD.Dotl + TD.Cl;   
        end    


        function TD = Distribution_Np4(TD)

            if rem(TD.Nd,2) == 1
                TD.Nd=TD.Nd+1;
            end
            if TD.TubeAngle == 0 || TD.TubeAngle == 30
                TD.Ptx = TD.Pt;
            else
                TD.Ptx = (2*TD.Pt^2-2*TD.Pt^2*cos(2*TD.TubeAngle/180*pi))^0.5;
            end
            TD.Pty = TD.Pt*cos(TD.TubeAngle*pi/180);

            d1 = TD.wp/2+TD.do+(TD.Nd/2-1)*TD.Ptx;  

            d2 = (TD.do+TD.wp)/2;

            TD.Dotl = 2*(d1^2+d2^2)^0.5;

            xs0 = linspace(-(TD.Nd/2-1)*TD.Ptx-(TD.wp+TD.do)/2,-(TD.wp+TD.do)/2,TD.Nd/2);

            xs1 = xs0 - TD.Pt*sin(TD.TubeAngle*pi/180);

            TD.ys = [ones(1,TD.Nd/2)*d2,-ones(1,TD.Nd/2)*d2];

            TD.xs = [xs0, xs0];

            ny = ceil((TD.Dotl-TD.do-TD.wp/2)/(2*TD.Pty));
            for i = 1:ny
                TD.ys = [TD.ys, ones(1,TD.Nd/2)*i*TD.Pty+d2, -(ones(1,TD.Nd/2)*i*TD.Pty+d2)];

                if rem(i,2) == 1
                    TD.xs = [TD.xs, xs1, xs1];
                else
                    TD.xs = [TD.xs, xs0, xs0]; 
                end
            end
            TD.xs=[TD.xs,-TD.xs];
            TD.ys=[TD.ys, TD.ys];


            exclude = [];  % silineceklerin indexi, Demet cemberi disinda kalanlar
            for i =1:length(TD.xs)
                a = ((TD.xs(i))^2+(TD.ys(i))^2)^0.5+TD.do/2;
                b = (1+TD.Precision)*TD.Dotl/2;
                if  a >= b % Demet cemberi disinda kalanlar
                    exclude=[exclude,i]; 
                end
            end
            TD.xs(exclude)=[]; % sınırı geçenler silindi
            TD.ys(exclude)=[]; % sınırı geçenler silindi 
            TD.Nt = length(TD.xs);
            TD.Cl = (27.5*TD.Dotl + 44.5)/1e3; 
            TD.Ds = TD.Dotl + TD.Cl;              
        end



        function TD = BundleProperties(TD)
            TD.ys_unique = unique(TD.ys);
            TD.Nrow = length(TD.ys_unique);
            TD.Nt_row = zeros(1,TD.Nrow);
            for i = 1:TD.Nrow
                TD.Nt_row(i) = sum(TD.ys_unique(i) == TD.ys);
            end
            TD.Nt_row = flip(TD.Nt_row);
            TD.Nrow_w_up = sum(TD.ys_unique > TD.Ds/2-TD.Ds*TD.BCR);
            TD.Nrow_w_down = sum(TD.ys_unique < -(TD.Ds/2-TD.Ds*TD.BCR));

            TD.Nt_w_up = sum(TD.Nt_row(1:TD.Nrow_w_up));

            TD.Nt_w_down = sum(TD.Nt_row(end-TD.Nrow_w_down+1:end));

            TD.Nt = sum(TD.Nt_row);
            TD.Nt_c = TD.Nt - (TD.Nt_w_up + TD.Nt_w_down);
            TD.Nrow_c = TD.Nrow - (TD.Nrow_w_up  + TD.Nrow_w_down);
            
        end

        function TD = BaffleCut(TD)
            Height=TD.Ds/2-TD.Ds*TD.BCR;            % hedeflenen yarı perde yüksekliği
            if TD.Pty<=TD.do
                TD.ys_unique_abs = unique(abs(TD.ys_unique));
                difference = Height - TD.ys_unique_abs;
                [~, TD.BCRindx] = min(abs(difference));
                TD.BCR = (TD.Ds/2-TD.ys_unique_abs(TD.BCRindx))/TD.Ds;
            else
                TD.ys_unique_abs = unique(abs(TD.ys_unique));
                n_opt = length(TD.ys_unique_abs)-1;
                Opts = zeros(1,n_opt);
                for i = 1:n_opt
                    Opts(i) = 0.5*(TD.ys_unique_abs(i)+TD.ys_unique_abs(i+1));
                end
                difference=abs(Height-Opts);
    
                [~, Indx] = min(abs(difference));
                % I = TD.Ds/2 - Opts[Indx]
                
                TD.BCR = (TD.Ds/2 - Opts(Indx))/TD.Ds;
                TD.BCRindx = [Indx,Indx+1];
            end            
        end        

        function TD = BRR(TD)

             if TD.Pty<TD.do
                indx = TD.ys == TD.ys_unique_abs(TD.BCRindx);
                
                TD.ys(indx) = [];
                TD.xs(indx) = [];
                
                indx = TD.ys == -TD.ys_unique_abs(TD.BCRindx);
    
                TD.ys(indx) = [];
                TD.xs(indx) = [];         
             end

        end  

        function TD = DecreaseRow(TD)
            if TD.nDecRow>TD.Nrow_w_up
                TD.nDecRow = TD.Nrow_w_up;
            end
            for i = 1:TD.nDecRow
                indx = TD.ys == TD.ys_unique_abs(end-i+1);
                TD.ys(indx) = []; TD.xs(indx) = [];
                if TD.MirrorDecRow
                    indx = TD.ys == -TD.ys_unique_abs(end-i+1);
                    TD.ys(indx) = []; TD.xs(indx) = [];
                end
            end
        end

    end
     
    
    methods (Access = private, Static)
        function [xs,ys] = Circle(x,y,r,n)
            theta = linspace(0,2*pi,n);
            xs = x+r.*cos(theta);
            ys = y+r.*sin(theta);
        end
    end
end