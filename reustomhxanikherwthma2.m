clear all

r = 0.79; %puknothta se kg/m^3
v = 13.57*10^(-6); %kinhmatikh sunektikothta se m^2/s
L = [50 50 50 50 50 50 50 50 50 50 50 50 50 50 50 50 50 50 30]; %mhkh swlhnwn se m
I = 0.95; %deiktis i 
e = 0.01*I*10^(-3); %traxuthta se m
g = 9.81; %epitaxunsh ths baruhtas m^2/s



NNODE = 15; %plhthos kombwn
NELEM = 19; %plhthos swlhnwn 

zhthsh = [700 750 810 1000 1200 1300 1150 1050 1150 1200 1050 700];

u = zeros(1,NELEM);
u(1,:) = 4; %mesh apodekth taxuthta 

%pinakas pou deixnei tous geitonikous kombous
connectivity = [0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 
                1 0 1 1 0 0 0 0 0 0 0 0 0 0 0 
                0 1 0 0 1 0 0 0 0 0 0 0 0 0 0 
                0 1 0 0 1 0 1 0 0 0 0 0 0 0 0
                0 0 1 1 0 1 0 1 0 0 0 0 0 0 0 
                0 0 0 0 1 0 0 0 1 0 0 0 0 0 0
                0 0 0 1 0 0 0 1 0 1 1 0 0 0 0
                0 0 0 0 1 0 1 0 1 0 0 1 0 0 0
                0 0 0 0 0 1 0 1 0 0 0 0 1 0 0
                0 0 0 0 0 0 1 0 0 0 0 0 0 0 1
                0 0 0 0 0 0 1 0 0 0 0 0 0 0 1
                0 0 0 0 0 0 0 1 0 0 0 0 1 0 0
                0 0 0 0 0 0 0 0 1 0 0 1 0 1 0
                0 0 0 0 0 0 0 0 0 0 0 0 1 0 0
                0 0 0 0 0 0 0 0 0 1 1 0 0 0 0];
 
            
%pinakas pou deixnei tous kmbous pou enwnei mia grammh              
INDXNODE = [1 2
            2 3
            3 5
            2 4 
            4 5
            5 6 
            4 7
            5 8 
            6 9 
            11 7 
            7 8 
            8 9
            11 15 
            7 10
            8 12
            9 13
            15 10
            12 13
            13 14];
        
%arxikopoihsh piesewn se Pa 
Po = [30 29.5 29 29.1 28.8 28.6 28.9 28.7 28.5 26.9 28.1 28 28.2 27.8 27]*10^2;

%epilegmenes diametroi swlhnwn
d = [0.286 0.181 0.181 0.2537 0.1004 0.0885 0.1602 0.1004 0.1004 0.0603 0.181 0.1286 0.0722 0.0722 0.1286 0.1286 0.0722 0.1004 0.1447]; 
Re = zeros(1,NELEM);
        
%entopismenes apwleies
z = [0 2 0.9 2 2 0.9 2 2 2 0.9 2 0.9 0.7 2 2 2 2 0.9 2 ];
Re = zeros(1,NELEM);
        

number = length(zhthsh);
PP = {number};

for c = 1:length(zhthsh)
    II = zhthsh(c)/1000;
    QINOUT = [1000 -40 -60 -80 -150 -60 -70 -60 -20 -40 -60 -80 -60 -220 0]*(I*II)/3600; %katanalwseis se m^3/s

%Newton Raphson me entopismenes
 for t = 1:50000
     %upolgismos Reynolds (sthn prwth epanalipsi teinei sto apeiro)
      if t==1
        Re(1,:) = inf;
      else
        for i = 1:NELEM
            Re(i) = (u(i) * d(i))/v;
        end
      end
      
      
      %upologismos lamda apo sxesi Jain
      for i = 1:NELEM
          lamda(i) = 1/(1.14 - 2*log10((e/d(i)) + 21.25/Re(i)^0.9))^2 ;
      end
      
      
      %upologismos k 
      for i = 1:NELEM
          k(i) = (lamda(i)*L(i)*r*8)/((pi^2)*(d(i)^5)) + ((z(i)*8*r)/((pi^2)*(d(i)^4))) ;
      end
      
      
      %upologismos paroxwn
      Q = zeros(NELEM,1);
      for i = 1:NELEM
          if Po(INDXNODE(i,1)) < Po(INDXNODE(i,2))
              sign = 1;
          else
              sign = - 1;
          end
          Q(i)= sign*(abs(Po(INDXNODE(i,1))-Po(INDXNODE(i,2)))/k(i))^(1/2);
      end
      
      
      %e3iswseis sunexeias
      F = zeros(NNODE,1);
      Qi = zeros(NNODE,1);
      F(1) = 0;
      for i = 2:NNODE
          for j = 1:NNODE
              if connectivity(i,j)== 1
                  for m = 1:NELEM
                      if (i==INDXNODE(m,1) && j==INDXNODE(m,2)) 
                          Qi(i)= Q(m) + Qi(i) ;
                      elseif  (j==INDXNODE(m,1) && i==INDXNODE(m,2))
                          Qi(i)= - Q(m) + Qi(i) ;   
                      end
                  end
              end
          end
          F(i) = (Qi(i) + QINOUT(i)) ;
      end
      
      
      %iakwbiano mhtrwo
      Jacob = zeros(NNODE);
      Jacob1 = zeros(NNODE);
      Jacob2 = zeros(NNODE);
      
      for i = 1:NNODE
          for j = 1:NNODE
              if i == j
                  for q = 1:NNODE 
                      if connectivity(i,q) == 1 
                          for o = 1:NELEM
                              if INDXNODE(o,1) == i &&  INDXNODE(o,2)== q
                                  Jacob2(i,j) = -1/2*(1/sqrt(k(o)))*(1/sqrt(abs(Po(i) - Po(q))))+ Jacob2(i,j); 
                              else if INDXNODE(o,1) == q && INDXNODE(o,2)== i
                                      Jacob2(i,j) = -1/2*(1/sqrt(k(o)))*(1/sqrt(abs(Po(i) - Po(q))))+ Jacob2(i,j) ;
                                  end
                              end
                          end
                      end
                  end
                  %Jacob(i,j) = Jacob2 (i,j);
              else
                  if connectivity(i,j) == 1
                      for n = 1:NELEM
                          if INDXNODE(n,1) == i &&  INDXNODE(n,2)== j
                              Jacob1(i,j) = 1/2*(1/sqrt(k(n)))*(1/sqrt(abs(Po(i) - Po(j)))) + Jacob1(i,j);
                          else if INDXNODE(n,1) == j && INDXNODE(n,2)== i
                                  Jacob1(i,j) = 1/2*(1/sqrt(k(n)))*(1/sqrt(abs(Po(i) - Po(j)))) + Jacob1(i,j);
                              end
                          end
                      end
                  end
              end
              Jacob(i,j) = Jacob1(i,j)+ Jacob2(i,j);
          end
      end
      
      %epalitheysi iakwbianou mhtrwou
      for i =1:NNODE
          Sum (i) = sum(Jacob(i,:)) ;
      end
      
      Jacob(1,1) = 1 ;
      Jacob(1, 2:NNODE) = 0 ;
      F1 = -F;
      
      %epilush grammikou susthmatos
      dp = (Jacob\F1);
      %euresi diorthwmenwn piesewn
      Po = Po + dp';
      
      %euresi newn taxuthtwn
      for i =1:NELEM
          u(i) = (abs(Q(i))*4)/(pi*d(i)^2);
      end
 end
 PP{c} = Po;
end


time = [0 2 4 6 8 10 12 14 16 18 20 22];
for i = 1:5
    for j = 1:length(zhthsh)
    y = PP{j};
    y1(j) = y(i);
    end 
    figure (1)
    plot(time,y1*10^(-2))
    hold on
    xlabel('Ώρες της Ημέρας')
    ylabel('Πίεση Λειτουργίας [mbar]')
    ylim([28,30.5])
    grid on
    legend('Κόμβος 1','Κόμβος 2','Κόμβος 3','Κόμβος 4','Κόμβος 5')
end

for i = 6:10
    for j = 1:length(zhthsh)
    y = PP{j};
    y1(j) = y(i);
    end 
    figure (2)
    plot(time,y1*10^(-2))
    hold on
    xlabel('Ώρες της Ημέρας')
    ylabel('Πίεση Λειτουργίας [mbar]')
    grid on
    legend('Κόμβος 6','Κόμβος 7','Κόμβος 8','Κόμβος 9','Κόμβος 10')
end

for i = 11:15
    for j = 1:length(zhthsh)
    y = PP{j};
    y1(j) = y(i);
    end 
    figure (3)
    plot(time,y1*10^(-2))
    hold on
    xlabel('Ώρες της Ημέρας')
    ylabel('Πίεση Λειτουργίας [mbar]')
    grid on
    legend('Κόμβος 11','Κόμβος 12','Κόμβος 13','Κόμβος 14','Κόμβος 15')
end

 





