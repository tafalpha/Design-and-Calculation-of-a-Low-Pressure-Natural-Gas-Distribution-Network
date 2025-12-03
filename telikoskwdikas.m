clear all

r = 0.79; %πυκνότητα σε kg/m^3
v = 13.57*10^(-6); %κινηματική συνεκτίκοτητα σε m^2/s
L = [50 50 50 50 50 50 50 50 50 50 50 50 50 50 50 50 50 50 30]; %μήκη σωλήνων σε m
I = 0.95; %δείκτης i 
e = 0.01*I*10^(-3); %τραχύτητα σε m
g = 9.81; %επιτάχυνση της βαρύτητας σε m^2/s


NNODE = 15; %πλήθος κόμβων
NELEM = 19; %πλήθος σώληνων 
QINOUT = [1000 -40 -60 -80 -150 -60 -70 -60 -20 -40 -60 -80 -60 -220 0]*I/3600; %καταναλώσεις σε κάθε κόμβο σε m^3/s
u = zeros(1,NELEM);
u(1,:) = 4; %μέση αποδεκτή ταχύτητα σε κάθε σωλήνα σε m/s

%Εντοπισμένες απώλειες    
z = zeros(1,NELEM);


%πίνακας που δείχνει τους προσκείμενους κόμβους κάθε κόμβου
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
 
            
% πίνακας που δείχνει τους κόμβους τους οποίους ενώνει μία γραμμή             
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
        
%αρχικοποίηση των ολικών πιέσεων σε κάθε κόμβο σε bar 
Po = [30 29.5 29 29.1 28.8 28.6 28.9 28.7 28.5 26.9 28.1 28 28.2 27.8 27]*10^2;

%ταλικές διάμετροι σωλήνων 
d = [0.286 0.181 0.181 0.2537 0.1004 0.0885 0.1602 0.1004 0.1004 0.0603 0.181 0.1286 0.0722 0.0722 0.1286 0.1286 0.0722 0.1004 0.1447]; 
Re = zeros(1,NELEM);
        
%εντοπισμένες απώλειες
z = [0 2 0.9 2 2 0.9 2 2 2 0.9 2 0.9 0.7 2 2 2 2 0.9 2 ];

%Newton Raphson με εντοπισμένες απώλειες
 for t = 1:50000
     
     %Υπολογισμός αριθμού Reynolds (στην πρώτη επανάληψη τείνει στο άπειρο)
      if t==1
        Re(1,:) = inf;
      else
        for i = 1:NELEM
            Re(i) = (u(i) * d(i))/v;
        end
      end
      
      
      %Υπολογισμός συντελεστή αντίστασης λ μέσω σχέσης Jain
      for i = 1:NELEM
          lamda(i) = 1/(1.14 - 2*log10((e/d(i)) + 21.25/Re(i)^0.9))^2 ;
      end
      
      
      %Υπολογισμός συντελεστή συνολικών απωλειών k
      for i = 1:NELEM
          k(i) = (lamda(i)*L(i)*r*8)/((pi^2)*(d(i)^5)) + ((z(i)*8*r)/((pi^2)*(d(i)^4))) ;
      end
      
      
      %Υπολογισμός παροχών σε κάθε σωλήνα
      Q = zeros(NELEM,1);
      for i = 1:NELEM
          if Po(INDXNODE(i,1)) < Po(INDXNODE(i,2))
              sign = 1;
          else
              sign = - 1;
          end
          Q(i)= sign*(abs(Po(INDXNODE(i,1))-Po(INDXNODE(i,2)))/k(i))^(1/2);
      end
      
      
      %Εξισώσεις συνέχειας σε κάθε κόμβο
      F = zeros(NNODE,1);%πίνακας με τις εξισώσεις συνέχειας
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
      
      
      %Δημιουργία Ιακωβιανής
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
      
      %Επαλήθευση Ιακωβιανής
      for i =1:NNODE
          Sum (i) = sum(Jacob(i,:)) ;
      end
      
      Jacob(1,1) = 1 ;
      Jacob(1, 2:NNODE) = 0 ;
      F1 = -F;
      
      %Επίλυση του γραμμικού συστήματος και εύρεση των διορθώσεων των πιέσεων
      dp = (Jacob\F1);
      %Εύρεση των διορθωμένων πιέσεων
      Po = Po + dp';
      
      %Εύρεση νέων διορθωμένων ταχυτήτων
      for i =1:NELEM
          u(i) = (abs(Q(i))*4)/(pi*d(i)^2);
      end
 end
 
 
%Υπολογισμός στατικής πίεσης σε κάθε κόμβο
for i = 1:NNODE
    for j = 1:NNODE
        if connectivity(i,j)== 1
            for m = 1:NELEM
                if (i==INDXNODE(m,1) && j==INDXNODE(m,2)) 
                    Pst1(m) = Po(i) - (u(m)^2)/(2*g);
                    Pst2(m) = Po(j) - (u(m)^2)/(2*g);
                end
            end
        end
    end
end
