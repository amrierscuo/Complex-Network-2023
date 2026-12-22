% tnode_centralities.m
% Questo script analizza le centralità in una rete complessa.
% Gli indici di centralità considerati sono:

% 1. Centralità di Grado (Degree Centrality): 
%    La centralità di grado è una misura fondamentale in analisi di rete che 
%    quantifica l'importanza di un nodo basandosi sul numero di collegamenti (o archi)
%    che ha con altri nodi nella rete. Questa misura è particolarmente significativa
%    in reti non orientate, dove ciascun collegamento ha la stessa importanza.

%    In reti orientate, la centralità di grado può essere ulteriormente suddivisa
%    in 'centralità di grado in entrata' (in-degree) e 'centralità di grado in uscita' 
%    (out-degree). Il grado in entrata conta il numero di archi diretti verso il nodo, 
%    mentre il grado in uscita conta il numero di archi che partono dal nodo.

%    Un nodo con un alto grado in entrata è spesso visto come un nodo influente o 
%    popolare all'interno della rete, mentre un nodo con un alto grado in uscita può 
%    essere considerato come un grande diffusore o emittente di informazioni.
%
%    Calcolo:
%    La centralità di grado per un nodo in una rete è calcolata come il conteggio 
%    del numero totale di archi (o connessioni) che il nodo ha con altri nodi. 
%    Questo conteggio include sia i collegamenti in entrata che quelli in uscita in 
%    reti orientate, o semplicemente tutti i collegamenti in reti non orientate.

%    In MATLAB, la centralità di grado è calcolata utilizzando la funzione 'centrality'
%    applicata a un oggetto grafo (tipo 'graph' o 'digraph'). La funzione 'centrality'
%    con l'opzione 'degree' esegue il conteggio degli archi per ciascun nodo nel grafo.

%    Algoritmo MATLAB:
%    - Per un grafo non diretto ('graph'), MATLAB conta il numero di archi collegati 
%      a ciascun nodo. Questo è equivalente al conteggio del numero di nodi adiacenti.
%    - Per un grafo diretto ('digraph'), MATLAB distingue tra 'in-degree' e 'out-degree'.
%      - 'In-degree' conta il numero di archi entranti in un nodo.
%      - 'Out-degree' conta il numero di archi uscenti da un nodo.
%    - La funzione opera iterando su tutti i nodi del grafo e sommando il numero di 
%      archi per ciascun nodo. Questo processo è ottimizzato per essere efficiente 
%      anche su grandi reti.

%    Formule:
%    - Per un grafo non diretto: Degree(nodo) = Numero di archi connessi al nodo
%    - Per un grafo diretto: 
%      - In-degree(nodo) = Numero di archi che entrano nel nodo
%      - Out-degree(nodo) = Numero di archi che escono dal nodo

%    Esempio:
%    Se un nodo è connesso a 5 altri nodi in una rete, la sua centralità di grado è 5.
%    Questo significa che il nodo ha cinque connessioni dirette con altri nodi nella rete.

%    Limitazioni:
%    - La centralità di grado non tiene conto della qualità o dell'importanza dei nodi 
%      a cui un dato nodo è connesso(nessun peso).
%    - In reti grandi e complesse, un alto grado potrebbe non necessariamente
%      implicare un'alta importanza a livello globale della rete.

% 2. Centralità di Vicinanza (Closeness Centrality):
%    La centralità di Closeness è una misura che indica quanto un nodo è 'vicino' 
%    a tutti gli altri nodi in una rete. In termini più tecnici, è basata sull'inverso 
%    della somma delle distanze più corte da un nodo a tutti gli altri nodi nella rete. 
%    Un valore elevato di centralità di Closeness implica che un nodo è rapidamente 
%    raggiungibile da altri nodi, giocando un ruolo cruciale nella diffusione delle 
%    informazioni o risorse nella rete.

%    Calcolo:
%    Per calcolare la centralità di Closeness di un nodo, si sommano le distanze 
%    più corte dal nodo a tutti gli altri nodi nella rete e si prende l'inverso 
%    di questa somma. In formule, se d(i, j) è la distanza più breve dal nodo i 
%    al nodo j, allora la centralità di vicinanza C(i) è data da:
%    C(i) = 1 / (Σ d(i, j) per tutti j ≠ i)

%    Algoritmo MATLAB:
%    - MATLAB calcola la centralità di Closeness utilizzando la funzione 'centrality'
%      con l'opzione 'closeness' su un oggetto grafo.
%    - Internamente, MATLAB utilizza algoritmi di ricerca del cammino minimo, 
%      come l'algoritmo di Floyd-Warshall o Dijkstra, per calcolare le distanze più 
%      brevi tra i nodi.
%    - La somma di queste distanze è poi utilizzata per calcolare l'inverso della 
%      somma totale, determinando la centralità di Closeness per ciascun nodo.

%    Limitazioni:
%    - In reti sparse o in reti con molti cluster separati, la centralità di Closeness 
%      può non essere significativa, poiché alcune parti della rete potrebbero essere 
%      irraggiungibili da certi nodi.
%    - La centralità di vicinanza assume che tutte le connessioni siano ugualmente 
%      importanti, il che potrebbe non essere vero in tutte le applicazioni.

% 3. Centralità di Intermediazione (Betweenness Centrality):
%    La centralità di Betweenness è una misura cruciale in analisi di rete 
%    che quantifica il ruolo di un nodo come intermediario nei percorsi più brevi 
%    tra coppie di nodi nella rete. Un alto valore di centralità di Betweenness 
%    indica che un nodo agisce frequentemente come punto di passaggio (o 'ponte') 
%    in molti percorsi più brevi, rendendolo strategico per il controllo del flusso 
%    di informazioni o risorse nella rete.

%    Calcolo:
%    Per calcolare la centralità di Betweenness di un nodo, si considera il numero 
%    di volte che il nodo si trova sui percorsi più brevi tra tutte le coppie di nodi 
%    nella rete. La formula per calcolarla è data da:
%    C_B(i) = Σ (σ(j, k | i) / σ(j, k)) per tutte le coppie j, k dove j ≠ k ≠ i
%    dove σ(j, k) è il numero totale di percorsi più brevi dal nodo j al nodo k 
%    e σ(j, k | i) è il numero di tali percorsi che passano attraverso il nodo i.

%    Algoritmo MATLAB:
%    - MATLAB calcola la centralità di Betweennes usando la funzione 'centrality'
%      con l'opzione 'betweenness' su un oggetto grafo.
%    - Internamente, MATLAB utilizza algoritmi di ricerca del cammino minimo per 
%      determinare tutti i percorsi più brevi tra coppie di nodi e quindi conteggia 
%      il numero di volte che ciascun nodo compare in questi percorsi.
%    - L'operazione viene eseguita per ogni nodo della rete, fornendo un quadro 
%      completo del suo ruolo come intermediario nei percorsi più brevi.

%    Limitazioni:
%    - La centralità di Betweenness può essere sensibile a modifiche nella 
%      struttura della rete, come l'aggiunta o rimozione di nodi o archi.
%    - Può non essere altrettanto informativa in reti con molti percorsi paralleli 
%      dove la funzione di Betweenness è distribuita tra più nodi.

% 4. Centralità Eigenvector(Eigenvector Centrality):
%    La centralità Eigenvector, valuta l'importanza 
%    di un nodo in una rete non solo in base al numero di collegamenti, ma anche 
%    in base alla qualità o all'importanza dei nodi a cui è collegato. Un nodo 
%    ha un'alta centralità di autovettore se è connesso a nodi che sono a loro 
%    volta importanti o ben connessi nella rete. 

%    Calcolo:
%    La centralità Eigenvector di un nodo in una rete è calcolata come il 
%    valore di un componente di un autovettore corrispondente all'autovalore 
%    massimo della matrice di adiacenza della rete. In termini matematici, se A 
%    è la matrice di adiacenza, allora la centralità di autovettore è data dall'equazione:
%    Ax = λx
%    dove A è la matrice di adiacenza, x è l'autovettore corrispondente all'autovalore 
%    massimo λ. Il valore di centralità per ogni nodo è dato dalla corrispondente 
%    componente nell'autovettore x.

%    Algoritmo MATLAB:
%    - MATLAB calcola la centralità Eigenvector utilizzando la funzione 'centrality'
%      con l'opzione 'eigenvector' su un oggetto grafo.
%    - Internamente, MATLAB utilizza metodi numerici per calcolare gli autovalori e 
%      gli autovettori della matrice di adiacenza(come il metodo dele potenze,QR,SVD). Il calcolo si concentra 
%      sull'identificazione dell'autovalore massimo e del suo corrispondente autovettore.
%    - L'autovettore risultante fornisce la misura della centralità di autovettore 
%      per ciascun nodo, con i valori maggiori che indicano un'alta centralità 
%      nell'ambito della rete.

%    Limitazioni:
%    - La centralità Eigenvector può essere influenzata da nodi che hanno molti 
%      collegamenti ma che non sono necessariamente centrali in termini di flusso 
%      di informazioni o risorse.
%    - Potrebbe non essere efficace in reti con molte componenti isolate o in reti 
%      dove la centralità è uniformemente distribuita.

% 5. Centralità PageRank:
%    La centralità PageRank è un'evoluzione della centralità Eigenvector
%    che introduce un fattore di casualità nel calcolo dell'importanza di un nodo 
%    in una rete. Inizialmente sviluppato da Google per classificare le pagine web, 
%    il PageRank assegna un punteggio di importanza a ciascun nodo basandosi non 
%    solo sul numero di collegamenti, ma anche sulla qualità e sull'importanza dei 
%    nodi collegati.

%    Calcolo:
%    Il calcolo del PageRank si basa sulla navigazione casuale di un 'surfer' in 
%    una rete. In ogni passo, il 'surfer' può scegliere di seguire un collegamento 
%    esistente con una certa probabilità (d, tipicamente 0.85) o saltare a un nodo 
%    casuale nella rete con probabilità 1-d. Il punteggio PageRank di un nodo è 
%    quindi la probabilità di trovarsi in quel nodo in un lungo termine di navigazione.
%    La formula del PageRank è:
%    PR(i) = (1-d)/N + d Σ (PR(j)/L(j)) per tutti i nodi j che puntano a i
%    dove N è il numero totale di nodi nella rete, PR(j) è il PageRank del nodo j, 
%    e L(j) è il numero di collegamenti uscenti dal nodo j.

%    Algoritmo MATLAB:
%    - MATLAB calcola il PageRank utilizzando la funzione 'centrality' con l'opzione 
%      'pagerank' su un oggetto grafo.
%    - L'algoritmo di PageRank implementato in MATLAB utilizza tecniche di algebra lineare 
%      e metodi iterativi per approssimare la distribuzione del PageRank su tutti 
%      i nodi della rete.
%    - Il processo iterativo continua finché la distribuzione di PageRank non converge 
%      a un valore stabile, indicando l'importanza relativa di ciascun nodo nella rete.

%    Limitazioni:
%    - In reti con molte componenti isolate o in reti non fortemente connesse, 
%      il PageRank può essere distorto, privilegiando nodi in componenti maggiormente connesse.
%    - La presenza di 'dead ends' (nodi senza collegamenti uscenti) o 'spider traps' 
%      (cicli di nodi che si riferiscono l'un l'altro) può influenzare il calcolo 
%      del PageRank e richiedere l'implementazione di strategie di correzione.

% 6. Centralità del Sottografo Esponenziale (Exponential Subgraph Centrality):
%    Questa forma di centralità si basa sull'idea che l'importanza di un nodo 
%    può essere determinata dai cammini chiusi che partono da lui e tornano a lui: 
%    un cammino di lunghezza k pesa 1/k!, quindi contano di più quelli corti.
%    Concettualmente, ciò richiederebbe il calcolo dell'esponenziale della matrice 
%    di adiacenza, un compito computazionalmente impegnativo.

%    In un contesto matematico più ampio, il calcolo dell'esponenziale di una matrice
%    può essere collegato agli integrali di Stieltjes. Questi integrali permettono 
%    di sommare in modo continuo le funzioni ponderate, fornendo una base teorica 
%    per considerare tutte le possibili connessioni (o percorsi) in una rete.

%    Tuttavia, il calcolo diretto di questi integrali è complesso, quindi si ricorre 
%    alle formule di quadratura per semplificarlo. Queste formule consentono di 
%    approssimare un integrale complesso attraverso somme finite, rendendo 
%    il calcolo più praticabile.

%    Per la centralità del sottografo esponenziale, si utilizza l'algoritmo di Lanczos, 
%    che opera sui sottospazi di Krylov. Questo metodo trasforma la matrice di 
%    adiacenza in una forma tridiagonale più semplice, mantenendo le informazioni 
%    essenziali sui percorsi nella rete. Il risultato è una matrice tridiagonale J, 
%    che è un'approssimazione semplificata ma efficace della matrice originale.

%    Il passo finale è il calcolo dell'esponenziale di J (expm(J)). Questo si avvicina 
%    all'esponenziale della matrice di adiacenza originale, catturando l'essenza 
%    della centralità del sottografo esponenziale in un modo computazionalmente 
%    efficiente.
%    Limitazioni:
%    - Computazionalmente onerosa, specialmente per reti di grandi dimensioni.
%    - Possibili problemi numerici e di stabilità con l'algoritmo di Lanczos.
%    - Potrebbe non essere informativa in reti con strutture irregolari o componenti isolate.


% 7. Centralità del Risolvente (Resolvent Centrality):
%    Il risolvente invece di fare somma righe come nell Katz Centrality prende l'elemento diagonale
%    Questo indice di centralità misura l'influenza di un nodo nella rete 
%    considerando non solo i collegamenti diretti, ma anche quelli indiretti 
%    di varie lunghezze. Utilizza la matrice risolvente, che è una forma 
%    di rappresentazione della rete che tiene conto dei cammini di lunghezza 
%    variabile tra i nodi.
%    
%    La centralità della risolvente di un nodo è influenzata dalla sua 
%    posizione nella rete e dalle connessioni dei nodi a cui è direttamente 
%    e indirettamente collegato. Un nodo con alta centralità della risolvente 
%    è posizionato in modo tale da poter influenzare efficacemente un gran 
%    numero di altri nodi nella rete, sia direttamente che indirettamente.
%    
%    Il calcolo si basa sull'inversione della matrice (I - αA), dove I è la 
%    matrice identità, A è la matrice di adiacenza della rete, e α è un 
%    parametro che determina l'importanza relativa dei percorsi a diverse 
%    distanze: un percorso di lunghezza k pesa α^k. Un valore di α piccolo 
%    enfatizza i collegamenti diretti, mentre un valore più alto dà più peso 
%    ai percorsi più lunghi.
%    Limitazioni:
%    - Richiede l'inversione della matrice (I - αA), che può essere dispendiosa e soggetta a errori numerici.
%    - Potrebbe non riflettere accuratamente l'importanza dei nodi in reti con strutture topologiche complesse.
%    - La scelta del parametro α è cruciale e può influenzare i risultati.


% 8. Centralità di Katz:
%    Fa somma righe. 
%    Generalizzazione della centralità eigenvector, che tiene conto anche dei percorsi indiretti.
%    Assegna un punteggio più alto ai nodi che sono connessi a molti nodi che sono a loro volta connessi.
%    La Centralità di Katz differisce dalla centralità Eigenvector per la sua capacità di considerare
%    anche percorsi di lunghezza maggiore, attribuendo un certo peso anche alle connessioni indirette.
%
%    Il calcolo della Centralità di Katz si basa sull'utilizzo di un parametro alpha (α), 
%    che modula l'importanza attribuita ai percorsi di diverse lunghezze. 
%    Un valore più basso di α dà maggiore importanza ai collegamenti diretti.
%
% Due Metodi per il Calcolo della Centralità di Katz:
% - Metodo Lineare:
%   Questo metodo si basa sull'inversione della matrice (I - αA), dove I è la matrice identità 
%   e A è la matrice di adiacenza della rete. È più efficiente per reti di dimensioni ridotte 
%   o medie e meno sensibile a problemi numerici come l'overflow. Il risultato fornisce un punteggio 
%   di centralità che riflette l'influenza di un nodo tenendo conto sia dei collegamenti diretti 
%   che di quelli indiretti.
%
% - Metodo Basato su 'expm':
%   Utilizza la funzione matematica 'expm' per calcolare l'esponenziale della matrice di adiacenza shiftata (A - μI),
%   dove μ è generalmente scelto come l'autovalore massimo di A. Questo metodo è più adatto per reti di grandi 
%   dimensioni con una struttura complessa e molte connessioni, poiché cattura in modo più accurato l'influenza 
%   di percorsi lunghi e complessi. Tuttavia, può essere più lento e soggetto a problemi numerici come overflow
%   o imprecisioni nei calcoli degli esponenziali di matrici di grandi dimensioni.
%   Attenzione: qui un percorso di lunghezza k pesa 1/k! invece di α^k, quindi è un indice diverso 
%   da quello di Katz e a volte l'ordine dei nodi può cambiare.
%    Limitazioni:
%    - Computazionalmente intensiva per reti di grandi dimensioni, specialmente con il metodo 'expm'.
%    - Può essere influenzata da nodi ad alto grado che non sono centrali per il flusso di informazioni.
%    - La scelta di α può portare a risultati diversi, con rischio di sovrastima o sottovalutazione dei collegamenti indiretti.

% 9. Centralità di Reti Temporali (Temporal Network Centrality):
%    Valuta la centralità in reti che cambiano nel tempo, considerando 
%    la dinamica temporale nella valutazione della centralità dei nodi.
%    Si basa sull'uso di un tensore, che può esser visto come un'estensione multidimensionale 
%    di una matrice, per rappresentare le relazioni tra i nodi in diversi 
%    istanti temporali.

%    - Broadcast Centrality: 
%      Si calcola costruendo una matrice a blocchi (tensore) dove ogni blocco
%      sulla diagonale rappresenta la matrice di adiacenza in un determinato istante temporale. 
%      La formula utilizzata è: B = [αA1, I, ..., 0; 0, αA2, ..., 0; ...; 0, ..., 0, αAn],
%      dove Ai rappresenta la matrice di adiacenza all'istante i e le identità I, sopra 
%      la diagonale, collegano ogni istante al successivo. Si risolve (I - B)x = [0; ...; 0; 1]
%      e la centralità broadcast è il primo blocco di x, cioè la somma delle righe di 
%      (I - αA1)^-1 * ... * (I - αAn)^-1, riflettendo la capacità di un nodo di influenzare altri nodi.

%    - Receive Centrality: 
%      Simile al calcolo della broadcast centrality, ma in questo caso, si considera
%      la capacità di un nodo di ricevere informazioni. La matrice a blocchi è 
%      costruita con le identità sotto la diagonale invece che sopra.
%      La formula utilizzata è: B = [αA1, 0, ..., 0; I, αA2, ..., 0; ...; 0, ..., I, αAn].
%      Si risolve (I - B)x = [1; 0; ...; 0] e la centralità receive è l'ultimo blocco di x,
%      cioè la somma delle colonne dello stesso prodotto (vale se le matrici Ai sono simmetriche).

%    In entrambi i casi, il calcolo richiede la costruzione di una matrice a blocchi
%    che rappresenta la rete in diversi momenti temporali, connessa in modo 
%    appropriato a seconda che si stia misurando la broadcast o la receive centrality.
%    - La scelta tra broadcast e receive dipende dall'obiettivo specifico dell'analisi:
%    se l'interesse è nel capire come le informazioni o influenze si diffondono dalla 
%    fonte, si utilizza la broadcast centrality; se l'interesse è nel capire come e 
%    quanto rapidamente un nodo riceve informazioni, si utilizza la receive centrality.    
%    Limitazioni:
%    - Gestione complessa e computazionalmente intensiva delle reti tramite tensori.
%    - Suscettibile a variazioni significative a seconda della scala temporale e dinamica della rete.
%    - Le misure di broadcast e receive centrality possono non catturare pienamente l'importanza dei nodi in momenti diversi.


% 10. Reti Multilayer:
%    Sono reti di reti: ogni strato è una rete a sé, ma ci sono punti in cui gli strati comunicano
%    (esempio: bus e metro hanno alcune fermate in comune).
%    - I nodi si ripetono in ogni strato. La matrice a blocchi ha gli strati sulla diagonale e,
%      fuori, un 1 tra le copie dello stesso nodo quando è attivo in tutti e due gli strati.
%    - La copia del nodo i nello strato k ha indice i + (k-1)n.
%    - Qui si calcola Katz sulla matrice a blocchi e ogni nodo somma i valori delle sue copie.
%      La somma è una scelta fatta qui: non esiste un solo modo di unire gli strati.
%    - Le reti temporali sono un caso particolare: gli strati sono in ordine di tempo e si può
%      solo andare avanti.

% 11. Hub e Authority (algoritmo HITS), per reti orientate:
%    Un buon hub punta a buone authority, una buona authority è puntata da buoni hub.
%    Con A(i,j) = 1 se l'arco va da i a j: hub = autovettore dominante di A*A',
%    authority = autovettore dominante di A'*A.

% 12. Vettore di Fiedler (graph partitioning):
%    Divide i nodi in due gruppi cercando di tagliare pochi archi. Si usa il Laplaciano L = D - A:
%    il secondo autovalore è la connettività algebrica (zero se la rete non è connessa) e il suo
%    autovettore ordina i nodi. Il numero di archi tagliati è R = s'*L*s/4, con s = +1 o -1.

% 13. Quadratura di Gauss e Gauss-Radau:
%    Ogni passo di Lanczos dà una formula di quadratura per l'elemento diagonale di expm(A).
%    Gauss si avvicina dal basso, Gauss-Radau con il nodo b (maggiore degli autovalori) dall'alto.


% -- Comandi utili --
% Per ulteriori dettagli su ciascun indice, usare il comando `help` seguito dal nome dell'indice.
% Esempio: `help centrality`, help tnode_centralities.m per visualizzare questi commenti.
% close all,clear all,clc 

% Chiedi all'utente se desidera connettere il grafo
connectGraph = input('Vuoi aumentare la probabilità di avere una rete connessa? (si/no): ', 's');

% Genera il grafo complesso
n = randi([10, 200]);

if strcmpi(connectGraph, 'Si') || strcmpi(connectGraph, 'si') || strcmp(connectGraph, 's')
    % Scegliendo m_erdrey = ceil((n * log(n))/2), siamo vicino alla soglia critica dove 
    % la probabilità che il grafo sia connesso inizia a diventare significativa.
    m_erdrey = ceil((n * log(n))); % più probabile
else
    % Se l'utente non desidera un grafo connesso, si sceglie un valore di m inferiore,
    % mantenendo un numero di archi che non garantisce la connettività.
    m_erdrey = randi([10, min(199, n*(n-1)/2)]); % mai più archi di quanti ne possano esistere
    %m_erdrey = 3; %ceil(n); 
end
    A = erdrey(n, m_erdrey);

% Crea il grafo
G = graph(A);

% Stampa del numero di nodi e archi
fprintf('Numero di nodi: %d\n', numnodes(G));
fprintf('Numero di archi: %d\n', numedges(G));

% Visualizzazione della rete
figure;
plot(G);
title('Visualizzazione della Rete Complessa');


% Generazione di M matrici di adiacenza temporali
M = 10;%randi([1, 10]);  % Numero di "fette" temporali, massimo 20
T = zeros(n, n, M);  % Inizializzazione del tensore T

while true
    choice = menu('Seleziona l''indice di centralità:', ...
        'Degree', 'Closeness', 'Betweenness', 'Eigenvector', 'PageRank', ...
        'Exp Subgraph', 'Resolvent', 'Katz', 'Temp Net', 'Color Plots', ...
        'Multilayer', 'Hub e Authority', 'Fiedler', 'Quadratura', 'Proprietà', 'Esci');

    if choice == 16 || choice == 0
        break; % Uscita dal ciclo se l'utente sceglie 'Esci' o chiude il menu
    end

    if choice == 13
        % Vettore di Fiedler: divide la rete in due gruppi tagliando pochi archi
        n1 = input('Inserisci il numero di nodi del primo gruppo: ');
        while ~isscalar(n1) || n1 < 1 || n1 > n-1 || n1 ~= floor(n1)
            fprintf('Numero non valido. Deve essere un intero compreso tra 1 e %d. Riprova.\n', n-1);
            n1 = input('Inserisci il numero di nodi del primo gruppo: ');
        end
        [gruppo, lambda2, cutSize, ordine] = fiedler_part(A, n1);
        if max(conncomp(G)) > 1
            disp('Attenzione: la rete non è connessa, il secondo autovalore del Laplaciano è zero.');
        end
        fprintf('Secondo autovalore del Laplaciano: %f\n', abs(lambda2));
        fprintf('Gruppi di %d e %d nodi, archi tagliati (cut size): %d\n', sum(gruppo), sum(~gruppo), round(cutSize));
        clf;
        subplot(1, 2, 1);
        p = plot(G, 'MarkerSize', 6);
        p.XData(~gruppo) = p.XData(~gruppo) + 1.3*(max(p.XData) - min(p.XData)); % I due gruppi si disegnano separati
        highlight(p, find(gruppo), 'NodeColor', 'r');
        highlight(p, find(~gruppo), 'NodeColor', 'b');
        [r, c] = find(triu(A));
        tagliati = gruppo(r) ~= gruppo(c);
        highlight(p, r(tagliati), c(tagliati), 'EdgeColor', [0.9 0.6 0], 'LineWidth', 2);
        title('Due gruppi');
        subplot(1, 2, 2);
        spy(A(ordine, ordine));
        title('Adiacenza ordinata');
        continue;
    elseif choice == 14
        % Quadratura: due valori che stringono dal basso e dall'alto quello esatto
        node = input('Inserisci il nodo da studiare: ');
        while ~isscalar(node) || node < 1 || node > n || node ~= floor(node)
            fprintf('Numero non valido. Deve essere un intero compreso tra 1 e %d. Riprova.\n', n);
            node = input('Inserisci il nodo da studiare: ');
        end
        [gauss, radau] = quad_exp(A, node);
        E = expm(full(A));
        esatto = E(node, node);
        fprintf('%-8s %-20s %-20s\n', 'Passo', 'Gauss (sotto)', 'Gauss-Radau (sopra)');
        for k = 1:length(gauss)
            fprintf('%-8d %-20.8f %-20.8f\n', k, gauss(k), radau(k));
        end
        fprintf('Valore esatto con expm: %.8f\n', esatto);
        clf;
        semilogy(1:length(gauss), gauss, 'o-', 1:length(radau), radau, 's-');
        yline(esatto, '--');
        legend('Gauss (sotto)', 'Gauss-Radau (sopra)', 'Valore esatto');
        xlabel('Passi di Lanczos');
        title(sprintf('Exp Subgraph del nodo %d con la quadratura', node));
        continue;
    elseif choice == 15
        clf;
        net_props(G, A);
        continue;
    end

    % Richiesta del numero di nodi importanti
    m = input('Inserisci il numero di nodi importanti da identificare: ');
    while ~isscalar(m) || m < 1 || m > numnodes(G) || m ~= floor(m)
        fprintf('Numero non valido. Deve essere un intero compreso tra 1 e %d. Riprova.\n', numnodes(G));
        m = input('Inserisci il numero di nodi importanti da identificare: ');
    end

    if choice == 10
        % Chiamata alla funzione centr_colors
        centrality_colors(A, m); 
        continue; % Continua il ciclo per tornare al menu principale
    end
    if choice == 11
        % Rete multilayer: ogni strato è una rete, le copie dei nodi misti sono collegate
        tipoRete = input('Scegli la rete multilayer (trasporti/casuale): ', 's');
        while ~strcmp(tipoRete, 'trasporti') && ~strcmp(tipoRete, 'casuale')
            disp('Scelta non valida. Per favore scrivi trasporti oppure casuale.');
            tipoRete = input('Scegli la rete multilayer (trasporti/casuale): ', 's');
        end
        if strcmp(tipoRete, 'trasporti')
            % Esempio visto a lezione: 3 fermate e 3 reti di trasporto
            T_multi = zeros(3, 3, 3);
            T_multi(:, :, 1) = [0 0 1; 0 0 0; 1 0 0];
            T_multi(:, :, 2) = [0 1 0; 1 0 0; 0 0 0];
            T_multi(:, :, 3) = [0 1 0; 1 0 0; 0 0 0];
            nomiStrati = {'CTM', 'METRO', 'ARST'};
            nomiNodi = {'Matteotti', 'Repubblica', 'Giotto'};
        else
            numStrati = input('Inserisci il numero di strati (da 2 a 6): ');
            while ~isscalar(numStrati) || numStrati < 2 || numStrati > 6 || numStrati ~= floor(numStrati)
                disp('Numero non valido. Deve essere un intero compreso tra 2 e 6.');
                numStrati = input('Inserisci il numero di strati (da 2 a 6): ');
            end
            T_multi = zeros(10, 10, numStrati);
            for k = 1:numStrati
                T_multi(:, :, k) = full(erdrey(10, 7));
            end
            nomiStrati = arrayfun(@(k) sprintf('Strato %d', k), 1:numStrati, 'UniformOutput', false);
            nomiNodi = arrayfun(@num2str, 1:10, 'UniformOutput', false);
        end
        m_multi = min(m, size(T_multi, 1)); % le reti multilayer hanno meno nodi
        [topIndices, topValues, copie] = multi_net(T_multi, m_multi);

        fprintf('Top %d nodi della rete multilayer (Katz, somma delle copie):\n', m_multi);
        for i = 1:m_multi
            fprintf('Nodo %s: Centralità = %f, nei singoli strati: %s\n', nomiNodi{topIndices(i)}, topValues(i), sprintf('%.4f ', copie(topIndices(i), :)));
        end

        A_multi = multi_adj(T_multi);
        close all;
        figure;
        spy(A_multi);
        hold on;
        for k = 1:size(T_multi, 3)-1 % Linee tra un blocco e l'altro
            xline(k*size(T_multi, 1) + 0.5, ':');
            yline(k*size(T_multi, 1) + 0.5, ':');
        end
        hold off;
        title('Matrice a blocchi della rete multilayer');
        esplora_strati(T_multi, A_multi, topIndices, copie, nomiStrati, nomiNodi, 'Strati della rete multilayer');
        continue;
    elseif choice == 12
        % Hub e Authority servono su reti orientate: si dà un verso a caso a ogni arco
        [r, c] = find(triu(A));
        scambia = rand(size(r)) < 0.5;
        partenza = r;
        partenza(scambia) = c(scambia);
        arrivo = c;
        arrivo(scambia) = r(scambia);
        A_dir = sparse(partenza, arrivo, 1, n, n); % A_dir(i,j) = 1 se l'arco va da i a j
        G_dir = digraph(A_dir);
        [iHub, valHub, iAut, valAut] = hits_centr(A_dir, m);
        fprintf('Top %d hub e authority della rete orientata:\n', m);
        for i = 1:m
            fprintf('Hub %d: %f (archi in uscita %d)   Authority %d: %f (archi in entrata %d)\n', ...
                iHub(i), valHub(i), outdegree(G_dir, iHub(i)), iAut(i), valAut(i), indegree(G_dir, iAut(i)));
        end
        clf;
        subplot(1, 2, 1);
        p = plot(G_dir);
        highlight(p, iHub, 'NodeColor', 'r', 'MarkerSize', 8);
        title('Hub');
        subplot(1, 2, 2);
        p = plot(G_dir);
        highlight(p, iAut, 'NodeColor', 'r', 'MarkerSize', 8);
        title('Authority');
        continue;
    end

    % Calcolo dell'indice di centralità
    if choice <= 5
        centralityTypes = {'degree', 'closeness', 'betweenness', 'eigenvector', 'pagerank'};
        %tic
        centr = centrality(G, centralityTypes{choice}); % centr e non centrality, altrimenti copre la funzione
        %toc; % Termina il monitoraggio del tempo
        %fprintf('Tempo impiegato per %s centrality: %f secondi.\n', centralityTypes{choice}, toc);
       [sortedValues, sortedIndices] = sort(centr, 'descend');
        topIndices = sortedIndices(1:m);
        topValues = sortedValues(1:m);
    elseif choice == 9
    close all;
    fprintf('Numero di "fette" temporali (%d).\n', M);
    n_temp = 10; % Dimensione fissa per le matrici di adiacenza temporali
    T_net = zeros(n_temp, n_temp, M); % Inizializzazione del tensore T_net
    
    for k = 1:M
        %A_net = smallw(n_temp, 2, 0.1);
        A_net = erdrey(n_temp,9);
        % erdrey dà già una matrice simmetrica. Con il prodotto l'elemento (i,j) diventa il numero di
        % vicini in comune tra i e j: la rete diventa quella dei cammini di lunghezza 2, con i pesi.
        A_net = A_net * A_net'; % Rete dei vicini in comune (simmetrica)
        %A_net = full(A_net); % Alternativa: rete originale, solo collegamenti diretti (commentare la riga sopra)
        A_net = A_net - diag(diag(A_net)); % Eliminare i self-loop
        T_net(:, :, k) = A_net;
    end

    % Chiede all'utente di inserire l'indice massimo delle fette da visualizzare
    indice_massimo = input('Inserisci l''indice massimo delle fette da visualizzare: ');

    % Verifica che l'indice inserito sia valido
    while ~isscalar(indice_massimo) || indice_massimo < 1 || indice_massimo > M || indice_massimo ~= floor(indice_massimo)
        fprintf('Indice non valido. L''indice deve essere compreso tra 1 e %d.\n', M);
        indice_massimo = input('Inserisci l''indice massimo delle fette da visualizzare: ');
    end

    % Genera automaticamente gli indici delle fette da visualizzare
    indici_fette = 1:indice_massimo;

    % Calcolo e visualizzazione dei nodi di centralità per le fette selezionate
    centralityType = input('Scegli il tipo di centralità (broadcast/receive): ', 's');
    while ~strcmp(centralityType, 'broadcast') && ~strcmp(centralityType, 'receive')
        disp('Scelta non valida. Per favore scrivi broadcast oppure receive.');
        centralityType = input('Scegli il tipo di centralità (broadcast/receive): ', 's');
    end
    m_temp_net = min(m, n_temp); % le reti temporali hanno solo n_temp nodi
    [topIndices, topValues] = temp_net(T_net, m_temp_net, centralityType);
    
    % Calcola il numero di subplot per riga in base alle fette selezionate
    numSubplotsPerRow = ceil(sqrt(indice_massimo));
    figure; % Crea una nuova figura
    
    for idx = 1:indice_massimo
        k = indici_fette(idx);
        A_net = T_net(:, :, k); % Estrai la matrice di adiacenza per la fetta selezionata
        G_net = graph(A_net); % Crea il grafo per la fetta selezionata
        
        subplot(numSubplotsPerRow, numSubplotsPerRow, idx); % Adatta il subplot alla selezione
        p = plot(G_net, 'Layout', 'force'); % Visualizza il grafo
        title(sprintf('Fetta Temporale %d', k)); % Aggiungi un titolo al subplot
        
        % Evidenzia i nodi importanti
        highlight(p, topIndices, 'NodeColor', 'r', 'MarkerSize', 10);
    end
    
    sgtitle('Visualizzazione delle Fette Temporali fino all''Indice Selezionato con Nodi Evidenziati'); % Titolo generale
    
    % Le stesse fette una sopra l'altra: ogni nodo passa solo all'istante successivo
    B_net = zeros(n_temp*indice_massimo);
    for k = 1:indice_massimo-1
        idx = (k-1)*n_temp + (1:n_temp);
        B_net(idx, idx+n_temp) = eye(n_temp);
    end
    fprintf('Top %d nodi per l''indice di centralità scelto:\n', m_temp_net);
    for i = 1:m_temp_net
        fprintf('Indice %d: Centralità = %f\n', topIndices(i), topValues(i));
    end

    gradi_net = squeeze(sum(T_net(:, :, indici_fette) > 0, 2)); % Nodi più grandi se hanno più collegamenti
    esplora_strati(T_net(:, :, indici_fette), B_net, topIndices, gradi_net, ...
        arrayfun(@(k) sprintf('Istante %d', k), indici_fette, 'UniformOutput', false), ...
        arrayfun(@num2str, 1:n_temp, 'UniformOutput', false), 'Fette temporali dal basso verso l''alto');

        continue; % Continua il ciclo per tornare al menu principale

    else
        switch choice
            case 6
                [topIndices, topValues] = exp_sub_centr(A, m);
            case 7
                [topIndices, topValues] = res_sub_centr(A, m);
            case 8
                fprintf('Scegli il metodo per calcolare Katz centrality:\n');
                fprintf('1 - Metodo lineare\n');
                fprintf('2 - Metodo basato su expm\n');
                methodChoice = input('Inserisci il numero corrispondente alla tua scelta: ');
                while ~isscalar(methodChoice) || (methodChoice ~= 1 && methodChoice ~= 2)
                    disp('Scelta non valida. Per favore scegli 1 per il metodo lineare o 2 per il metodo basato su expm.');
                    methodChoice = input('Inserisci il numero corrispondente alla tua scelta: ');
                end
                if methodChoice == 1
                    method = 'linear';
                else
                    method = 'exp';
                end
                [topIndices, topValues] = katz_centr(A, m, method);
        end
    end

    % Stampa dei risultati e preparazione dei dati per la visualizzazione grafica
    fprintf('Top %d nodi per l''indice di centralità scelto:\n', m);
    centralitiesForPlot = zeros(numnodes(G), 1); % Vettore per tutti i nodi inizializzato a zero
    
    for i = 1:m
        fprintf('Indice %d: Centralità = %f\n', topIndices(i), topValues(i));
        centralitiesForPlot(topIndices(i)) = topValues(i); % Imposta la centralità per i nodi selezionati
    end
    
    % Visualizzazione della rete con i nodi colorati in base alla loro centralità
    clf; % Pulisce la figura, altrimenti dopo i subplot disegna nell'ultimo riquadro
    p = plot(G, 'MarkerSize', 6);
    p.NodeCData = centralitiesForPlot; % Assegna il vettore di centralità ai nodi nel grafico
    colormap jet; % Utilizza una colormap
    colorbar; % Mostra la colorbar per interpretare i valori di centralità
    title('Visualizzazione della Rete con Centralità dei Nodi');
end


% -- Funzioni di centralità --

% Funzione exp_sub_centr
function [i, val] = exp_sub_centr(A, m)
    n = size(A, 1); % Numero di nodi
    centralities = zeros(n, 1); % Vettore per memorizzare la centralità di ogni nodo
    kmax = min(n, 20); % Numero massimo di iterazioni
    U = zeros(n, kmax); % Preallocazione di U

    for node = 1:n
        u = zeros(n, 1);
        u(node) = 1; % Vettore iniziale
        J = zeros(n); % Matrice tridiagonale J
        tol = 1e-5; % Tolleranza
        g = 0; % Inizializzazione di g
        betaa = 0;% se non lo faccio da problemi
        
        for k = 1:kmax
            U(:, k) = u; % Aggiornamento di U
            alfa = u' * A * u;
            utilde = A * u - alfa * u - betaa * U(:, max(k-1, 1));
            betaa = norm(utilde);

            J(k, k) = alfa;
            E = expm(J(1:k, 1:k));%Matrice esponenziale e non esponenziale dei coefficienti
            g0 = g; % Valore dell'iterazione precedente
            g = E(1, 1); % Centralità del nodo corrente

            if betaa < tol
                break; % Uscita se beta è troppo piccolo
            end

%criterio di cauchy, prendendo risultati di 2 iterazioni successive e vedere se stanno variando, ho convergenza se non stanno variando tanto
%calcoliamo l'iterazione sucessiva |g-g0|/|g|>tol, la mia flag di rientro sarà |g-g0|>|g|*tol(tolleranza da fissare) 
            if k > 1 && abs(g - g0) < tol * abs(g)
                break;
            end

            u = utilde / betaa;
            
            if k < n
                J(k + 1, k) = betaa;
                J(k, k + 1) = betaa;
            end
        end

        centralities(node) = g;
    end

    [sortedValues, sortedIndices] = sort(centralities, 'descend');
    i = sortedIndices(1:m);
    val = sortedValues(1:m);
end


function [i, val] = katz_centr(A, m, method)
%tic
    % Controllo del numero di argomenti in ingresso e impostazione del metodo di default.
    if nargin < 3
        method = 'linear'; % Metodo di default
    end
    
    % Dimensione della matrice di adiacenza.
    n = size(A, 1);
    % Calcolo del massimo autovalore in modulo per determinare alpha.
    rhoA = max(abs(eigs(A, 1)));
    % Impostazione di alpha per assicurare la convergenza (alpha < 1/rho(A)).
    alpha = 0.9 / rhoA;
    if strcmp(method, 'linear')
        % Metodo lineare: calcolo della centralità di Katz direttamente.
        assert(alpha < 1/rhoA, 'Alpha is too large and may cause the Katz centrality to diverge.');
        katzCentrality = (eye(n) - alpha * A) \ ones(n, 1);
    elseif strcmp(method, 'exp')
        % Metodo basato sulla funzione matriciale con uso di expm.
        
        % Lo shift della matrice è una tecnica numerica per aumentare la stabilità
        % del calcolo dell'esponenziale di una matrice, particolarmente utile
        % per evitare l'overflow in matrici con autovalori di grande modulo.
        mu = rhoA; % Autovalore massimo per lo shift.
        A_shifted = A - mu * eye(n); % Applicazione dello shift.
        
        % Uso della funzione expm per calcolare l'esponenziale della matrice shiftata.
        % expm è basata sull'approssimazione di Padé con scaling and squaring: divide la matrice
        % per una potenza di 2, ne approssima l'esponenziale e poi eleva più volte al quadrato.
        try
            katzCentrality = expm(A_shifted) * ones(n, 1);
        catch
            error('Overflow encountered in matrix exponential');
        end
        
        % Dopo aver calcolato l'esponenziale di A_shifted, è necessario
        % "disfare" lo shift moltiplicando per e^mu.
        katzCentrality = katzCentrality * exp(mu);
        
        % Normalizzazione per confronto equo dei valori di centralità.
        katzCentrality = katzCentrality / max(katzCentrality);
    else
        % Gestione dell'errore se il metodo fornito non è riconosciuto.
        error('Metodo non riconosciuto. Scegli "linear" o "exp".');
    end
    
    % Ordinamento dei nodi in base al loro valore di centralità e selezione dei top m.
    [sortedValues, sortedIndices] = sort(katzCentrality, 'descend');
    i = sortedIndices(1:m);
    val = sortedValues(1:m);
    %toc
%fprintf('Tempo impiegato per katz_centr: %f secondi.\n', toc);
end

function [i, val] = res_sub_centr(A, m)
%tic
    n = size(A, 1);
    rhoA = max(abs(eigs(A, 1)));
    alpha = 0.9 / rhoA;
    resolventCentrality = zeros(n, 1);
    for j = 1:n
        ei = zeros(n, 1);
        ei(j) = 1;
        y = (eye(n) - alpha * A) \ ei;
        resolventCentrality(j) = y(j);
    end
    [sortedValues, sortedIndices] = sort(resolventCentrality, 'descend');
    i = sortedIndices(1:m);
    val = sortedValues(1:m);
%toc
%fprintf('Tempo impiegato per res_sub_centr: %f secondi.\n', toc);
 end

function [i, val] = temp_net(T, m, centralityType)
tic
    M = size(T, 3);  % Numero di fette temporali
    n = size(T, 1);  % Dimensione di ciascuna rete
    B = zeros(M*n);  % Inizializzazione della matrice a blocchi

    % Calcolo del più grande autovalore in valore assoluto per ogni "fetta" temporale
    rho = max(arrayfun(@(k) abs(eigs(T(:,:,k), 1, 'largestabs')), 1:M));
    alpha = 0.9 / rho;

    % Riempimento della matrice a blocchi
    for k = 1:M
        idx = (k-1)*n + (1:n);  % Indici per la k-esima fetta temporale

        B(idx, idx) = alpha * T(:,:,k);

        if k < M
            if strcmp(centralityType, 'broadcast')
                B(idx, idx+n) = eye(n);
            elseif strcmp(centralityType, 'receive')
                B(idx+n, idx) = eye(n);
            end
        end
    end

    if strcmp(centralityType, 'broadcast')
        E = [zeros((M-1)*n, 1); ones(n, 1)];  % Per la centralità broadcast
    elseif strcmp(centralityType, 'receive')
        E = [ones(n, 1); zeros((M-1)*n, 1)];  % Per la centralità receive
    end

    xbig = (eye(M*n) - B) \ E;%risoluzione S.L.
    if strcmp(centralityType, 'broadcast')
        xbig = xbig(1:n);  %taglio, prima "fetta" temporale
    elseif strcmp(centralityType, 'receive')
        xbig = xbig((M-1)*n + (1:n));  %taglio, ultima "fetta" temporale
    end

    [sortedValues, sortedIndices] = sort(xbig, 'descend');
    i = sortedIndices(1:m);
    val = sortedValues(1:m);
    toc
fprintf('Tempo impiegato per temp_net: %f secondi.\n', toc);
end

function centrality_colors(A, m)
    % Creazione del grafo da una matrice di adiacenza A
    G = graph(A, 'omitselfloops');
    
    % Inizia la misura del tempo totale
    total_start_time = tic;

    % Calcolo delle diverse centralità, misurando il tempo di ognuna
    calcTimes = zeros(8, 1);
    calc_start_time = tic;
    centrDegree = centrality(G, 'degree');
    calcTimes(1) = toc(calc_start_time);
    calc_start_time = tic;
    centrCloseness = centrality(G, 'closeness');
    calcTimes(2) = toc(calc_start_time);
    calc_start_time = tic;
    centrBetweenness = centrality(G, 'betweenness');
    calcTimes(3) = toc(calc_start_time);
    calc_start_time = tic;
    centrEigenvector = centrality(G, 'eigenvector');
    calcTimes(4) = toc(calc_start_time);
    calc_start_time = tic;
    centrPageRank = centrality(G, 'pagerank');
    calcTimes(5) = toc(calc_start_time);
    n = numnodes(G);
    centrExpSub = zeros(n, 1);
    centrResolvent = zeros(n, 1);
    centrKatz = zeros(n, 1);
    calc_start_time = tic;
    [indici, valori] = exp_sub_centr(A, n);
    centrExpSub(indici) = valori;
    calcTimes(6) = toc(calc_start_time);
    calc_start_time = tic;
    [indici, valori] = res_sub_centr(A, n);
    centrResolvent(indici) = valori;
    calcTimes(7) = toc(calc_start_time);
    calc_start_time = tic;
    [indici, valori] = katz_centr(A, n, 'linear');
    centrKatz(indici) = valori;
    calcTimes(8) = toc(calc_start_time);

    % Inizializza una cell array per memorizzare i risultati
    results = cell(8, 4); % Aggiunta di una colonna per i valori dei nodi migliori
    
    % Funzione per plottare il grafo e evidenziare i top m nodi
    function plotAndHighlight(graph, centralityValues, subplotIndex, numTopNodes, titleText)
        subplot_start_time = tic; % Inizia la misurazione del tempo per il subplot
        subplot(2, 4, subplotIndex);
        p = plot(graph, 'MarkerSize', 4);
        p.NodeCData = centralityValues;
        colormap turbo;
        colorbar;
        title(titleText);

        % Ordina e seleziona i top m nodi
        [~, sortedIndices] = sort(centralityValues, 'descend');
        topIndices = sortedIndices(1:numTopNodes);

        % Evidenzia i top m nodi con un marker più grande
        highlight(p, topIndices, 'MarkerSize', 10);

        % Memorizza i risultati nella cell array
        topValues = centralityValues(topIndices);
        results{subplotIndex, 1} = titleText;
        results{subplotIndex, 2} = topIndices;
        results{subplotIndex, 3} = topValues;
        results{subplotIndex, 4} = toc(subplot_start_time); % Tempo impiegato per il disegno
        
        % Stampa il tempo di calcolo di questa centralità sotto il subplot
        subplot(2, 4, subplotIndex);
        text(0.5, -0.15, sprintf('Time: %.4f sec', calcTimes(subplotIndex)), 'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    % Plotta e evidenzia i top m nodi per ciascuna centralità
    clf; % Pulisce la figura dai grafici precedenti
    plotAndHighlight(G, centrDegree, 1, m, 'Degree Centrality');
    plotAndHighlight(G, centrCloseness, 2, m, 'Closeness Centrality');
    plotAndHighlight(G, centrBetweenness, 3, m, 'Betweenness Centrality');
    plotAndHighlight(G, centrEigenvector, 4, m, 'Eigenvector Centrality');
    plotAndHighlight(G, centrPageRank, 5, m, 'PageRank Centrality');
    plotAndHighlight(G, centrExpSub, 6, m, 'Exp Subgraph Centrality');
    plotAndHighlight(G, centrResolvent, 7, m, 'Resolvent Centrality');
    plotAndHighlight(G, centrKatz, 8, m, 'Katz Centrality');

    % Visualizzazione del tempo totale e stampa della tabella
    total_end_time = toc(total_start_time);
    fprintf('\nTop %d Nodi per ogni Centralità e Tempo Impiegato:\n', m);
    fprintf('-------------------------------------------------------------\n');
    fprintf('%-25s %-15s %-15s %-15s\n', 'Centralità', 'Nodi Migliori', 'Tempo Disegno', 'Tempo Calcolo');
    fprintf('-------------------------------------------------------------\n');
    for i = 1:8
        centralityName = results{i, 1};
        topNodes = results{i, 2};
        elapsedTime = results{i, 4};
        computationTime = calcTimes(i);
        topNodesStr = strjoin(arrayfun(@num2str, topNodes, 'UniformOutput', false), ', ');
        fprintf('%-25s %-15s %-15.4f %-15.4f\n', centralityName, topNodesStr, elapsedTime, computationTime);
    end
    
    % Stampa dei valori delle centralità
    fprintf('\nValori di Centralità per i Nodi Migliori:\n');
    fprintf('-------------------------------------------------------------\n');
    fprintf('%-25s %-15s\n', 'Centralità', 'Valori');
    fprintf('-------------------------------------------------------------\n');
    for i = 1:8
        centralityName = results{i, 1};
        topValues = results{i, 3};
        topValuesStr = strjoin(arrayfun(@(x) sprintf('%.4f', x), topValues, 'UniformOutput', false), ', ');
        fprintf('%-25s %-15s\n', centralityName, topValuesStr);
    end
    
    % Stampa del tempo totale impiegato
    fprintf('\nTempo totale: %.4f sec\n', total_end_time);
end

% Matrice a blocchi di una rete multilayer: sulla diagonale gli strati, fuori i nodi misti
function A_multi = multi_adj(T)
    n = size(T, 1); % Numero di nodi di ogni strato
    M = size(T, 3); % Numero di strati
    A_multi = zeros(M*n); % Il nodo i dello strato k ha indice i + (k-1)*n
    attivo = false(n, M); % attivo(i, k): il nodo i ha almeno un collegamento nello strato k

    for k = 1:M
        idx = (k-1)*n + (1:n);
        A_multi(idx, idx) = T(:, :, k);
        attivo(:, k) = any(T(:, :, k), 2);
    end

    % Un nodo presente in due strati (fermata mista) collega le sue due copie
    for k = 1:M-1
        for l = k+1:M
            for j = find(attivo(:, k) & attivo(:, l))'
                A_multi((k-1)*n + j, (l-1)*n + j) = 1;
                A_multi((l-1)*n + j, (k-1)*n + j) = 1;
            end
        end
    end
end

% Centralità di Katz su una rete multilayer
function [i, val, copie] = multi_net(T, m)
    n = size(T, 1);
    M = size(T, 3);
    A_multi = multi_adj(T);
    [indici, valori] = katz_centr(A_multi, M*n, 'linear');
    copie = zeros(n, M);
    copie(indici) = valori; % copie(i, k): centralità del nodo i nello strato k
    somma = sum(copie, 2); % Ogni nodo somma i valori delle sue copie

    [sortedValues, sortedIndices] = sort(somma, 'descend');
    i = sortedIndices(1:m);
    val = sortedValues(1:m);
end

% Mostra gli strati in 3D e permette di studiarne uno alla volta
function esplora_strati(T, B, topIndices, dimensioni, nomiStrati, nomiNodi, titolo)
    n = size(T, 1);
    M = size(T, 3);
    scelto = 0; % 0 = tutti gli strati
    disp('Linee continue: collegamenti dentro lo strato. Linee tratteggiate: collegamenti tra le copie dello stesso nodo.');
    disp('In rosso i nodi più importanti, vuoti i nodi senza collegamenti in quello strato.');
    figure;
    while true
        clf;
        if scelto == 0
            plot_layers(T, B, topIndices, dimensioni, nomiStrati, nomiNodi, 0);
            set(gca, 'Position', [0.12 0.03 0.85 0.87]); % Il disegno occupa quasi tutta la finestra
            title(titolo);
        else
            subplot(1, 2, 1);
            plot_layers(T, B, topIndices, dimensioni, nomiStrati, nomiNodi, scelto);
            % Lo stesso strato visto in piano, con i nodi nelle stesse posizioni
            subplot(1, 2, 2);
            angoli = 2*pi*(0:n-1)'/n + pi/2;
            p = plot(graph(T(:, :, scelto)), 'XData', cos(angoli), 'YData', sin(angoli), 'NodeLabel', nomiNodi, 'LineWidth', 1.5, 'MarkerSize', 6);
            highlight(p, topIndices, 'NodeColor', 'r', 'MarkerSize', 10);
            axis equal off;
            title(nomiStrati{scelto});
        end
        drawnow;

        scelto = input(sprintf('Strato da evidenziare (da 1 a %d, 0 per tutti, Invio per tornare al menu): ', M));
        while ~isempty(scelto) && (~isscalar(scelto) || scelto < 0 || scelto > M || scelto ~= floor(scelto))
            fprintf('Numero non valido. Deve essere un intero compreso tra 0 e %d. Riprova.\n', M);
            scelto = input('Strato da evidenziare (Invio per tornare al menu): ');
        end
        if isempty(scelto)
            break;
        end
    end
end

% Disegna gli strati uno sopra l'altro: stessa posizione (x,y) per le copie dello stesso nodo
% dimensioni(i, k) regola la grandezza del nodo i nello strato k, scelto > 0 mette in grigio gli altri strati
function plot_layers(T, B, topIndices, dimensioni, nomiStrati, nomiNodi, scelto)
    n = size(T, 1);
    M = size(T, 3);
    angoli = 2*pi*(0:n-1)'/n + pi/2;
    x = cos(angoli);
    y = sin(angoli);
    colori = lines(M);
    grigio = [0.8 0.8 0.8];
    scala = min(1, 5/M); % Con molti strati nodi e linee sono più piccoli
    if scelto > 0
        scala = 0.6*scala; % Disegno più piccolo accanto allo strato visto in piano
    end
    dimensioni = (5 + 9*dimensioni / max(dimensioni(:)))*scala;
    hold on;

    % Collegamenti tra strati diversi: linee tratteggiate
    [r, c] = find(triu(B));
    for j = 1:length(r)
        k = ceil(r(j)/n);
        l = ceil(c(j)/n);
        if k ~= l && (scelto == 0 || k == scelto || l == scelto) % Con uno strato scelto si vedono solo i suoi
            nodo = r(j) - (k-1)*n;
            nodo2 = c(j) - (l-1)*n;
            t = linspace(0, 1, 20);
            lato = 0.2*(l - k - 1)*sin(pi*t); % Se salta uno o più strati passa di lato
            coloreLinea = [0.7 0.7 0.7];
            spessore = 0.7;
            if any(topIndices == nodo)
                coloreLinea = [0.85 0.1 0.1]; % Copie di un nodo importante
                spessore = 1.3;
            end
            plot3((1-t)*x(nodo) + t*x(nodo2) + lato, (1-t)*y(nodo) + t*y(nodo2), (1-t)*k + t*l, '--', 'Color', coloreLinea, 'LineWidth', spessore);
        end
    end

    for k = 1:M
        acceso = (scelto == 0 || scelto == k);
        colore = grigio;
        if acceso
            colore = colori(k, :);
        end

        % Piano dello strato
        patch(1.35*[-1 1 1 -1], 1.35*[-1 -1 1 1], k*ones(1, 4), colore, 'FaceAlpha', 0.12, 'EdgeColor', colore);
        text(-1.35, 1.35, k, [nomiStrati{k} '  '], 'Color', colore, 'FontWeight', 'bold', 'HorizontalAlignment', 'right');

        % Collegamenti dentro lo strato: linee continue
        [r, c] = find(triu(T(:, :, k)));
        for j = 1:length(r)
            plot3([x(r(j)) x(c(j))], [y(r(j)) y(c(j))], [k k], '-', 'Color', colore, 'LineWidth', 1.8*scala);
        end

        % Nodi, con i più importanti in rosso
        attivo = any(T(:, :, k), 2);
        for j = 1:n
            coloreNodo = colore;
            if acceso && any(topIndices == j)
                coloreNodo = [0.85 0.1 0.1];
            end
            interno = coloreNodo;
            if ~attivo(j)
                interno = 'w'; % Nodo senza collegamenti in questo strato
            end
            plot3(x(j), y(j), k, 'o', 'MarkerSize', dimensioni(j, k), 'MarkerFaceColor', interno, 'MarkerEdgeColor', coloreNodo, 'LineWidth', 1.2*scala);
        end
        if acceso
            for j = 1:n
                lato = 'top'; % Etichetta sotto i nodi davanti e sopra quelli dietro
                if y(j) > 0
                    lato = 'bottom';
                end
                text(1.2*x(j), 1.2*y(j), k, nomiNodi{j}, 'HorizontalAlignment', 'center', 'VerticalAlignment', lato, 'FontSize', 8);
            end
        end
    end

    hold off;
    axis off;
    set(gca, 'SortMethod', 'childorder'); % Gli strati più alti si disegnano sopra gli altri
    altezza = min(2.2, 0.55*M);
    pbaspect([1 1 altezza]);
    % L'inclinazione dipende dal numero di strati, così i piani non si coprono. Si può ruotare con il mouse
    view(-12, min(28, atand(0.8*altezza / (M-1))));
end

% Hub e Authority con l'algoritmo HITS (metodo delle potenze)
function [iHub, valHub, iAut, valAut] = hits_centr(A, m)
    n = size(A, 1);
    tol = 1e-10; % Tolleranza
    x = ones(n, 1) / n; % Authority

    for k = 1:10000
        x0 = x; % Valore dell'iterazione precedente
        y = A * x; % Un buon hub punta a buone authority
        y = y / sum(y);
        x = A' * y; % Una buona authority è puntata da buoni hub
        x = x / sum(x);
        if norm(x - x0, 1) < tol
            break;
        end
    end

    [sortedValues, sortedIndices] = sort(y, 'descend');
    iHub = sortedIndices(1:m);
    valHub = sortedValues(1:m);
    [sortedValues, sortedIndices] = sort(x, 'descend');
    iAut = sortedIndices(1:m);
    valAut = sortedValues(1:m);
end

% Divisione della rete in due gruppi con il vettore di Fiedler
function [gruppo, lambda2, cutSize, ordine] = fiedler_part(A, n1)
    A = full(A);
    n = size(A, 1);
    L = diag(sum(A, 2)) - A; % Laplaciano L = D - A
    [V, D] = eig(L);
    [autovalori, pos] = sort(diag(D));
    lambda2 = autovalori(2); % Connettività algebrica
    [~, ordine] = sort(V(:, pos(2)), 'descend'); % Vettore di Fiedler ordinato

    % Si provano le due divisioni (n1 nodi nel primo o nel secondo gruppo) e si tiene il taglio minore
    s1 = -ones(n, 1);
    s1(ordine(1:n1)) = 1;
    s2 = -ones(n, 1);
    s2(ordine(1:n-n1)) = 1;
    R1 = s1' * L * s1 / 4;
    R2 = s2' * L * s2 / 4;
    if R1 <= R2
        gruppo = (s1 == 1);
        cutSize = R1;
    else
        gruppo = (s2 == 1);
        cutSize = R2;
    end
end

% Quadratura di Gauss e di Gauss-Radau per l'elemento (node,node) di expm(A)
function [gauss, radau] = quad_exp(A, node)
    n = size(A, 1);
    kmax = min(n, 15); % Numero massimo di passi di Lanczos
    b = full(max(sum(A, 2))); % Per Gershgorin nessun autovalore supera il grado massimo
    tol = 1e-10;
    u = zeros(n, 1);
    u(node) = 1; % Vettore iniziale
    uprec = zeros(n, 1);
    betaa = 0;
    J = [];
    gauss = [];
    radau = [];

    for k = 1:kmax
        utilde = A * u - betaa * uprec;
        alfa = u' * utilde;
        utilde = utilde - alfa * u;
        if k > 1
            J(k-1, k) = betaa;
            J(k, k-1) = betaa;
        end
        J(k, k) = alfa;
        betaa = norm(utilde);
        E = expm(J);
        gauss(k) = E(1, 1); % Gauss: valore per difetto

        if betaa < tol
            radau(k) = gauss(k); % Breakdown: il valore è già esatto
            break;
        end

        % Gauss-Radau: si aggiunge a J una riga scelta in modo che b sia un suo autovalore
        ek = zeros(k, 1);
        ek(k) = 1;
        delta = (J - b * eye(k)) \ (betaa^2 * ek);
        JR = [J, betaa * ek; betaa * ek', b + delta(k)];
        E = expm(JR);
        radau(k) = E(1, 1); % Gauss-Radau in b: valore per eccesso

        uprec = u;
        u = utilde / betaa;
    end
end

% Proprietà generali della rete
function net_props(G, A)
    A = full(A);
    n = numnodes(G);
    gradi = sum(A, 2);
    E = full(incidence(G)); % Matrice di incidenza: +1 e -1 agli estremi di ogni arco
    L = diag(gradi) - A; % Laplaciano
    autovalori = sort(eig(L));
    componenti = conncomp(G);
    numComp = max(componenti);

    % La rete è bipartita se si colora con due colori senza archi tra nodi dello stesso colore
    colore = zeros(1, n);
    for c = 1:numComp
        nodi = find(componenti == c);
        colore(nodi) = mod(distances(G, nodi(1), nodi), 2);
    end
    [r, c] = find(triu(A));
    bipartita = ~any(colore(r) == colore(c));
    risposta = {'no', 'si'};

    fprintf('\nProprietà della rete:\n');
    fprintf('Grado medio: %.2f, minimo %d, massimo %d\n', mean(gradi), min(gradi), max(gradi));
    fprintf('Componenti connesse: %d\n', numComp);
    fprintf('Connessa: %s\n', risposta{(numComp == 1) + 1});
    fprintf('Albero: %s\n', risposta{(numComp == 1 && numedges(G) == n-1) + 1});
    fprintf('Bipartita: %s\n', risposta{bipartita + 1});
    fprintf('Triangoli: %d\n', round(trace(A^3) / 6)); % A^k conta i cammini (walk) di lunghezza k
    fprintf('Raggio spettrale di A: %.4f\n', max(abs(eig(A))));
    fprintf('Connettività algebrica (secondo autovalore di L): %.4f\n', abs(autovalori(2)));
    fprintf('Differenza massima tra L = D - A ed E*E'': %g\n', max(max(abs(L - E*E'))));

    subplot(2, 2, 1);
    spy(A);
    title('Matrice di adiacenza');
    subplot(2, 2, 2);
    spy(E);
    title('Matrice di incidenza');
    subplot(2, 2, 3);
    histogram(gradi, 'BinMethod', 'integers');
    title('Distribuzione dei gradi');
    subplot(2, 2, 4);
    plot(autovalori, '.-');
    title('Autovalori del Laplaciano');
end
