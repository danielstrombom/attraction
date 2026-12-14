function U = LocustNew(N,t,K)
%Function to simulate the Buhl et al. locust experiments using Attraction 
%and Repulsion (K=0) and Alignment Only (K=1).


%INPUT PARAMETERS
%N=number of prawns
%t=total simulation time

%ARENA RELATED PARAMETERS
%Radius of outer wall
RA=40;
%Radius of inner wall
RB=17.5;

%BEHAVIOURAL PARAMETERS
%Ra=radius of repulsion
Ra=7;
%Rr=radius of repulsion
Rr=7;%7;
%delta=speed per time step 
delta=0.19;

if K==0 % Attraction and Repulsion (a=0)
%rr=relative strength of local repulsion
rr=1.0;%5;%0.5;
%relative strength of attraction
c=0.05;
%Alignment
a=0;
%E=error const, error=E*[randn,randn]
E=1/25;
elseif K==1 % Alignment Only (
%rr=relative strength of local repulsion
rr=0;%5;%0.5;
%relative strength of attraction
c=0;
%Alignment
a=0.05;
%E=error const, error=E*[randn,randn]
E=1/7;
end



kk=1; %

%INITIATE THE POPULATION
P=zeros(N,4); 
for i=1:N 
    r=rand;
    P(i,1)=(RB+rand*abs(RA-RB))*cos(r*2*pi); % Initiates x-coordinate.
    P(i,2)=(RB+rand*abs(RA-RB))*sin(r*2*pi); % Initiates y-coordinate.
    P(i,3)=cos(rand*2*pi); P(i,4)=sin(rand*2*pi);
end

PHI=[];

for k=100:t %For every time step
       
        PP=zeros(N,4); %Array to store temporary heading and position calculations)
        
        for i=1:N % For every particle.
                      
            % FIND NEIGHBORS AND CALCULATE DIRECTION OF REPULSION (REP)
            CMAL=nh2DGRA(i,P,Ra,Rr,0); 
            C=CMAL(1,:);
            REP=CMAL(2,:); %Local repulsive force
            AL=CMAL(3,:); %Local alignment
            
            %CALULATE NOISE AND CURRENT HEADING
            ERR=[randn,randn]; %Directional error vector
            err=(1/sqrt(ERR(1,1)^2+ERR(1,2)^2))*ERR; %Normalized directional error vector
            D=[P(i,3),P(i,4)]; %Previous heading

            %CALCULATE NEW HEADING
            Dir=D+a*AL+c*C+rr*REP+E*err; %(new heading = current heading + repulsion + noise)
                         
            %NORMALIZE NEW HEADING
            NormDir=(1/sqrt(Dir(1,1)^2+Dir(1,2)^2))*Dir; 
            
            %X & Y COMPONENTS OF NORMALIZED NEW HEADING
            PP(i,3)=NormDir(1,1);
            PP(i,4)=NormDir(1,2);
           
            %CACULATE NEW POSITION   
            PP(i,1)=P(i,1)+delta*NormDir(1,1); %New x-coordinate
            PP(i,2)=P(i,2)+delta*NormDir(1,2); %New y-coordinate         
            
            
            %MAKE SURE PARTICLE STAYS IN ARENA. IF NEW POSITION IS OUTSIDE
            %THE ARENA PARTICLE WILL ADOPT A HEADING THAT DEVIATES AS
            %LITTLE AS POSSIBLE FROM 'NEW HEADING' BUT KEEPS IT IN THE
            %ARENA.
            
            %Outer wall
            if sqrt(PP(i,1)^2+PP(i,2)^2)>RA-1.5*delta
                tt=atan2(NormDir(1,2),NormDir(1,1));
                ttt=tt;
                w=1;
                while sqrt(PP(i,1)^2+PP(i,2)^2)>RA-1.5*delta
                    if mod(w,2)==1
                        PP(i,1)=P(i,1)+delta*cos(tt); %New x-coordinate
                        PP(i,2)=P(i,2)+delta*sin(tt); %New y-coordinate
                        tt=tt+0.001;
                        w=w+1;
                        PP(i,3)=cos(tt);
                        PP(i,4)=sin(tt);
                    else
                        PP(i,1)=P(i,1)+delta*cos(ttt); %New x-coordinate
                        PP(i,2)=P(i,2)+delta*sin(ttt); %New y-coordinate
                        ttt=ttt-0.001;
                        w=w+1;
                        PP(i,3)=cos(ttt);
                        PP(i,4)=sin(ttt);
                    end 
                end
            end
            
            %Inner wall
            if sqrt(PP(i,1)^2+PP(i,2)^2)<RB+1.5*delta
                tt=atan2(NormDir(1,2),NormDir(1,1));
                ttt=tt;
                w=1;
                while sqrt(PP(i,1)^2+PP(i,2)^2)<RB+1.5*delta
                    if mod(w,2)==1
                        PP(i,1)=P(i,1)+delta*cos(tt); %New x-coordinate
                        PP(i,2)=P(i,2)+delta*sin(tt); %New y-coordinate
                        tt=tt+0.001;
                        w=w+1;
                        PP(i,3)=cos(tt);
                        PP(i,4)=sin(tt);
                    else
                        PP(i,1)=P(i,1)+delta*cos(ttt); %New x-coordinate
                        PP(i,2)=P(i,2)+delta*sin(ttt); %New y-coordinate
                        ttt=ttt-0.001;
                        w=w+1;
                        PP(i,3)=cos(ttt);
                        PP(i,4)=sin(ttt);
                    end 
                end
            end
            
            P(i,:)=PP(i,:); %Update particle
 
        end
        
      
        %PLOTTING
        if mod(k,10)==0 %Plot every 10th time step of the simulation
            hold off
            plot(P(:,1),P(:,2),'k.','markersize',10);
            hold on
            for r=1:N
                plot([P(r,1),P(r,1)+1*P(r,3)],[P(r,2),P(r,2)+1*P(r,4)],'r-');
            end    
            hold on
            plot(RA*cos(0:0.1:2*pi),RA*sin(0:0.1:2*pi),'-r');
            plot(RB*cos(0:0.1:2*pi),RB*sin(0:0.1:2*pi),'-r');
            xlabel('X position')
            ylabel('Y position')
            axis manual
            axis([-RA RA -RA RA]);    
            U(k)=getframe;
            kk=kk+1;
            
        
        end
        
        theta=atan2(P(:,2),P(:,1));
        alpha=atan2(P(:,4),P(:,3));
        chi=asin(sin(theta-alpha));
        phi=(2/(N*pi))*sum(chi);
        PHI=[PHI,phi];
    
        
end
 save P P
    figure;
    plot(1:size(PHI,2),PHI);
    ylim([-1 1])
    
  








    
   