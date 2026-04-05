#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* probleme lors des testes rencontré : 
- lorsque les deux brin finissent par la meme molécule alors solution affiché n'affiche pas la derniere etape 
*/
#define LONGUEUR_MAX_BRIN    500                    /* Longueur maximale d'un brin        */
#define MAX_OPERATION    (40 * LONGUEUR_MAX_BRIN)   /* Nombre max d'operations par solution */
#define TAILLE_MAX_POP    7000                      /* Taille maximale de la population   */

/* Types d'operations */
#define CHANGER  0
#define EFFACER  1
#define INSERER  2
#define PERMUTER 3

/* Molecules ADN */
#define MOL_A 0
#define MOL_C 1
#define MOL_G 2
#define MOL_T 3
#define VIDE  4     // lors de l'insertion et l'effacement on risque de créé des cases vides

/* Donnees du probleme (lues depuis fichier_entrer.txt) */
int WC, WE, WI, WP;
int LONGUEUR_BRIN;
int brin1[LONGUEUR_MAX_BRIN];
int brin2[LONGUEUR_MAX_BRIN];

/* Parametres de l'algo genetique (lus depuis fichier_parametre.txt) */
int    NB_INDIV;
int    NB_GEN;
double PROBA_CROIS;
double PROBA_MUT;
double PROBA_SELEC;

/* Une solution est une sequence d'operations d'alignement. Elle decrit comment passer de brin1 a brin2 */
typedef struct {
    int ops[MAX_OPERATION];                 // Sequence d'operations    
    int n;                                  // Nombre d'operations      
    int cout;                               // Cout total de la solution 
    int brin_modif[LONGUEUR_MAX_BRIN];      // tableau qui enregistre le brin une fois l'opération effectué 
    int molecule_modifie[MAX_OPERATION];    // tableau qui enregistre toute les nouvelles molécules
    int rang[MAX_OPERATION];                // tableau qui enregistre l'indice auquelle on est dans la molécule
} Solution;

Solution pop[TAILLE_MAX_POP];       /* enregistre les individues qui appartiennent à une génération */
Solution best;                      /* enregistre la meilleur solution */

/* déclaration des différente fonction */
int char_vers_mol(char c);
char mol_vers_char(int m);
double rand_double();
int rand_int(int n);
void lire_entree(const char *nom);
void lire_parametres(const char *nom);
int evaluer_cout(Solution *s);
Solution init_solution();
Solution croisement_sol(Solution *p1, Solution *p2);
void mutation_sol(Solution *s);
void selection_sol(Solution popu[TAILLE_MAX_POP]);
void algo_genetique();
void afficher_resultats();

int char_vers_mol(char c) {
    if (c == 'A') return MOL_A;
    if (c == 'C') return MOL_C;
    if (c == 'G') return MOL_G;
    if (c == 'T') return MOL_T;
    return 0;
}

char mol_vers_char(int m) {
    if (m == MOL_A) return 'A';
    if (m == MOL_C) return 'C';
    if (m == MOL_G) return 'G';
    if (m == MOL_T) return 'T';
    return '?';
}

double rand_double() {
    return (double)rand() / ((double)RAND_MAX + 1.0);
}

int rand_int(int n) {
    if (n <= 0) return 0;
    return rand() % n;
}

/*
 * Lecture du fichier d'entree (fichier_entrer.txt) :
 *
 *   WC WE WI WP    <- couts sur une meme ligne
 *   LONGUEUR_BRIN  <- longueur commune des deux brins
 *   C1             <- premier brin  (ex: AATACGGATG)
 *   C2             <- second  brin  (ex: AAGACTTTGA)
 */
void lire_entree(const char *nom) {
    FILE *f = fopen(nom, "r");
    
    if (!f) {
        fprintf(stderr, "Erreur : impossible d'ouvrir '%s'\n", nom);
        exit(1);
    }

    fscanf(f, "%d %d %d %d", &WC, &WE, &WI, &WP);
    fscanf(f, "%d", &LONGUEUR_BRIN);

    char buf[LONGUEUR_MAX_BRIN];

    fscanf(f, "%s", buf);
    for (int i = 0; i < LONGUEUR_BRIN; i++)
        brin1[i] = char_vers_mol(buf[i]);

    fscanf(f, "%s", buf);
    for (int i = 0; i < LONGUEUR_BRIN; i++)
        brin2[i] = char_vers_mol(buf[i]);

    fclose(f);


}

/*
 * Lecture du fichier de parametres (fichier_parametre.txt) :
 *
 *   NB_INDIV    <- nombre d'individus dans la population
 *   NB_GEN      <- nombre de generations
 *   PROBA_CROIS;     <- probabilite de croisement  (ex: 0.80)
 *   PROBA_SELEC <- probabilite de selection  (ex: 0.70)
 *   PROBA_MUT;       <- probabilite de mutation    (ex: 0.05)
 */
void lire_parametres(const char *nom) {
    FILE *f = fopen(nom, "r");
    if (!f) {
        printf("Fichier '%s' introuvable -> valeurs par defaut.\n\n", nom);
        return;
    }

    fscanf(f, "%d",  &NB_INDIV);
    fscanf(f, "%d",  &NB_GEN);
    fscanf(f, "%lf", &PROBA_CROIS);
    fscanf(f, "%lf", &PROBA_SELEC);
    fscanf(f, "%lf",  &PROBA_MUT);

    fclose(f);

    if (NB_INDIV  < 2)        NB_INDIV  = 2;
    if (NB_INDIV  > TAILLE_MAX_POP)  NB_INDIV  = TAILLE_MAX_POP;
}

/* Evalue une solution et renvoie le cout totale de la solution */
int evaluer_cout(Solution *s) {
    s->cout = 0;
    for(int i = 0; i < s->n; i++){

        if(s->ops[i] == CHANGER){
            s->cout = s->cout + WC;
        }

        else if(s->ops[i] == EFFACER){
            s->cout = s->cout + WE;
        }

        else if(s->ops[i] == INSERER){
            s->cout = s->cout + WI;
        }

        else if(s->ops[i] == PERMUTER){
            s->cout = s->cout + WP;
        }
    }

    return s->cout;

}

/*
 * Initialisation d'une solution aleatoire.
 * On parcourt brin1 et brin2 avec un curseur i.
 * Tantque a l'indice i les molécules du brin 1 et du brin 2 ne sont pas identique on continu de choisir aleatoirement une operation applicable
 * On enregistre aussi la nouvelle molécule et le rang dans lequel on est dans le brin
 */
Solution init_solution() {
    Solution s;
    s.n = 0;
    s.cout = 0;

    for(int k=0; k < LONGUEUR_BRIN; k++){
        s.brin_modif[k] = brin1[k];
    }

    for(int i=0; i < LONGUEUR_BRIN; i++) {
        while(s.brin_modif[i] != brin2[i]){
            double r = rand_double();

            // effectue un changement de molécule en vérifiant bien que la nouvelle molécule n est pas la même que l'ancienne 
            if (r < 0.25) {
                int nouvelle_mol = rand_int(4);
                if (nouvelle_mol != s.brin_modif[i]){
                    s.ops[s.n] = CHANGER;
                    s.brin_modif[i] = nouvelle_mol;
                    s.molecule_modifie[s.n] = nouvelle_mol;
                }
            } 

            // effectue une permutation seulement si  l'indice d'apres la molecule ne correspond pas 
            else if (r < 0.70 && i + 1 < LONGUEUR_BRIN && s.brin_modif[i+1] != brin2[i+1]) {
                
                if (s.brin_modif[i] != s.brin_modif[i+1]){
                    s.ops[s.n] = PERMUTER;
                    int temp_perm = s.brin_modif[i];
                    s.brin_modif[i] = s.brin_modif[i+1];
                    s.brin_modif[i+1] = temp_perm;          
                    }
            } 
            
            else if (r < 0.83) {
                s.ops[s.n] = EFFACER;
                int occu = 0;
                for(int j=i; j < LONGUEUR_BRIN - 1; j++){
                    s.brin_modif[j] = s.brin_modif[j+1];
                    occu = occu + 1;
                }

                s.brin_modif[i + occu] = VIDE;
                s.molecule_modifie[s.n] = s.brin_modif[i];
            } 
            
            // insert une molécule qui est différent comparé à l'ancienne
            else {
                int nouvel_mol = rand_int(4);

                if (nouvel_mol != s.brin_modif[i]){
                    s.ops[s.n] = INSERER;

                    for(int j=LONGUEUR_BRIN - 1; j > i; j=j-1){
                        s.brin_modif[j] = s.brin_modif[j-1];
                    }

                    s.brin_modif[i] = nouvel_mol;
                    s.molecule_modifie[s.n] = s.brin_modif[i];
                }
            }
            s.rang[s.n] = i;
            s.n++;
        }
    }

    return s;
}


Solution croisement_sol(Solution *p1, Solution *p2) {
    Solution enfant;
    enfant.n = 0;
    enfant.cout = 0;

    /* 1. Sécurité : si le parent 1 est vide, on retourne une copie du parent 2 */
    if (p1->n == 0) return *p2; 

    /* 2. On initialise le brin de l'enfant avec le brin de départ (brin1) */
    for (int k = 0; k < LONGUEUR_BRIN; k++) {
        enfant.brin_modif[k] = brin1[k];
    }

    /* 3. On choisit un point de coupe */
    int point_coupe = rand_int(p1->n);

    /* --- HÉRITAGE DU PARENT 1 --- */
    for (int i = 0; i < point_coupe; i++) {

        if (enfant.n >= MAX_OPERATION){
            break;
        }
        
        // On copie la génétique
        enfant.ops[enfant.n] = p1->ops[i];
        enfant.rang[enfant.n] = p1->rang[i];
        enfant.molecule_modifie[enfant.n] = p1->molecule_modifie[i];
        
        // On applique la modification sur le brin de l'enfant !
        int op = enfant.ops[enfant.n];
        int pos = enfant.rang[enfant.n];
        int mol = enfant.molecule_modifie[enfant.n];
        
        if (op == CHANGER) {
            enfant.brin_modif[pos] = mol;
        } 

        else if (op == PERMUTER && pos + 1 < LONGUEUR_BRIN) {
            int temp = enfant.brin_modif[pos];
            enfant.brin_modif[pos] = enfant.brin_modif[pos+1];
            enfant.brin_modif[pos+1] = temp;
        } 

        else if (op == EFFACER) {
            for(int j=pos; j < LONGUEUR_BRIN - 1; j++){
                enfant.brin_modif[j] = enfant.brin_modif[j+1];
            }
        } 

        else if (op == INSERER) {
            for(int j=LONGUEUR_BRIN - 1; j > pos; j--){
                enfant.brin_modif[j] = enfant.brin_modif[j-1];
            }
            enfant.brin_modif[pos] = mol;
        }

        enfant.n++;
    }

    // HÉRITAGE DU PARENT 2 
    for (int i = point_coupe; i < p2->n; i++) {
        if (enfant.n >= MAX_OPERATION) break;
        
        enfant.ops[enfant.n] = p2->ops[i];
        enfant.rang[enfant.n] = p2->rang[i];
        enfant.molecule_modifie[enfant.n] = p2->molecule_modifie[i];
        
        int op = enfant.ops[enfant.n];
        int pos = enfant.rang[enfant.n];
        int mol = enfant.molecule_modifie[enfant.n];
        
        if (op == CHANGER){
            enfant.brin_modif[pos] = mol;
        }

        else if (op == PERMUTER && pos + 1 < LONGUEUR_BRIN) {
            int temp = enfant.brin_modif[pos];
            enfant.brin_modif[pos] = enfant.brin_modif[pos+1];
            enfant.brin_modif[pos+1] = temp;
        } 

        else if (op == EFFACER) {
            for(int j=pos; j < LONGUEUR_BRIN - 1; j++){
                enfant.brin_modif[j] = enfant.brin_modif[j+1];
            }
        } 

        else if (op == INSERER) {
            for(int j=LONGUEUR_BRIN - 1; j > pos; j--) enfant.brin_modif[j] = enfant.brin_modif[j-1];
            enfant.brin_modif[pos] = mol;
        }

        enfant.n++;
    }

    // RÉPARATION DE L'ENFANT 
    // L'enfant a hérité de tout, on corrige les dernières différences pour atteindre brin2
    for(int i = 0; i < LONGUEUR_BRIN; i++) {
        while(enfant.brin_modif[i] != brin2[i] && enfant.n < MAX_OPERATION) {
            double r = rand_double();

            if (r < 0.25) {
                int nouvelle_mol = rand_int(4);
                if (nouvelle_mol != enfant.brin_modif[i]){
                    enfant.ops[enfant.n] = CHANGER;
                    enfant.molecule_modifie[enfant.n] = nouvelle_mol;
                    enfant.brin_modif[i] = nouvelle_mol;
                }
            } 

            else if (r < 0.70 && i + 1 < LONGUEUR_BRIN && enfant.brin_modif[i+1] != brin2[i+1]) {
                if (enfant.brin_modif[i] != enfant.brin_modif[i+1]){
                    enfant.ops[enfant.n] = PERMUTER;
                    int temp_perm = enfant.brin_modif[i];
                    enfant.brin_modif[i] = enfant.brin_modif[i+1];
                    enfant.brin_modif[i+1] = temp_perm;
                }
            } 

            else if (r < 0.83) {
                enfant.ops[enfant.n] = EFFACER;
                enfant.molecule_modifie[enfant.n] = enfant.brin_modif[i];
                int occu = 0;
                for(int j=i; j < LONGUEUR_BRIN - 1; j++){
                    enfant.brin_modif[j] = enfant.brin_modif[j+1];
                    occu = occu + 1;
                }
                enfant.brin_modif[i + occu] = VIDE;
            } 
            else {
                int nouvel_mol = rand_int(4);
                if (nouvel_mol != enfant.brin_modif[i]){
                    enfant.ops[enfant.n] = INSERER;
                    enfant.molecule_modifie[enfant.n] = nouvel_mol;
                    for(int j=LONGUEUR_BRIN - 1; j > i; j--){
                        enfant.brin_modif[j] = enfant.brin_modif[j-1];
                    }
                    enfant.brin_modif[i] = nouvel_mol;
                    
                }
            }
            enfant.rang[enfant.n] = i;
            enfant.n++;
        }
    }

    return enfant;
}

/* modifie une solution en  gardant la solution jusqu'à un rang aléatoire puis fait en sorte que la mutation soit bien une solution valable 
enfin appel la fonction evaluer_cout pour comparer la mutation à best */
void mutation_sol(Solution *s) {
    if (s->n == 0) return;

    // On coupe la solution à un endroit aléatoire (on "oublie" la fin) 
    int point_coupure = rand_int(s->n);
    s->n = point_coupure; 

    // On reconstruit le brin d'ADN jusqu'à ce point de coupure 
    for(int k=0; k < LONGUEUR_BRIN; k++){
        s->brin_modif[k] = brin1[k];
    }
    
    for (int i = 0; i < s->n; i++) {
        int op = s->ops[i];
        int pos = s->rang[i];
        int mol = s->molecule_modifie[i];
        
        if (op == CHANGER){
            s->brin_modif[pos] = mol;
        }

        else if (op == PERMUTER && pos + 1 < LONGUEUR_BRIN) {
            int temp = s->brin_modif[pos];
            s->brin_modif[pos] = s->brin_modif[pos+1];
            s->brin_modif[pos+1] = temp;
        }

        else if (op == EFFACER) {
            for(int j=pos; j < LONGUEUR_BRIN - 1; j++){
                s->brin_modif[j] = s->brin_modif[j+1];
            }
        }
        
        else if (op == INSERER) {
            for(int j=LONGUEUR_BRIN - 1; j > pos; j--) {
                s->brin_modif[j] = s->brin_modif[j-1];
            }
            s->brin_modif[pos] = mol;
        }
    }

    // On relance la réparation pour trouver un nouveau chemin vers brin2 
    for(int i = 0; i < LONGUEUR_BRIN; i++) {
        while(s->brin_modif[i] != brin2[i] && s->n < MAX_OPERATION) {
            double r = rand_double();

            if (r < 0.25) {
                int nouvelle_mol = rand_int(4);
                if (nouvelle_mol != s->brin_modif[i]){
                    s->ops[s->n] = CHANGER;
                    s->molecule_modifie[s->n] = nouvelle_mol;
                    s->brin_modif[i] = nouvelle_mol;
                }
            } 
            else if (r < 0.70 && i + 1 < LONGUEUR_BRIN && s->brin_modif[i+1] != brin2[i+1]) {
                if (s->brin_modif[i] != s->brin_modif[i+1]){
                    s->ops[s->n] = PERMUTER;
                    int temp_perm = s->brin_modif[i];
                    s->brin_modif[i] = s->brin_modif[i+1];
                    s->brin_modif[i+1] = temp_perm;
                }
            } 
            else if (r < 0.83) {
                s->ops[s->n] = EFFACER;
                s->molecule_modifie[s->n] = s->brin_modif[i];
                int occu = 0;
                for(int j=i; j < LONGUEUR_BRIN - 1; j++){
                    s->brin_modif[j] = s->brin_modif[j+1];
                    occu = occu + 1;
                }
                s->brin_modif[i + occu] = VIDE;
            } 
            else {
                int nouvel_mol = rand_int(4);
                if (nouvel_mol != s->brin_modif[i]){
                    s->ops[s->n] = INSERER;
                    s->molecule_modifie[s->n] = nouvel_mol;
                    for(int j=LONGUEUR_BRIN - 1; j > i; j--){
                        s->brin_modif[j] = s->brin_modif[j-1];
                    }
                    s->brin_modif[i] = nouvel_mol;
                }
            }

            s->rang[s->n] = i;
            s->n++;
        }
    }

    /* On évalue le nouveau coût pour voir si la mutation a été bénéfique */
    s->cout = evaluer_cout(s);
    if (s->cout < best.cout) {
        best = *s;
    }
}

/* regarde tout les cout des individus si la probabilité est inferieur a PROBA_SELEC alors on supprime l'individu 
avec le cout le plus faible sinon on en supprime un au hazard (sauf si c est le meilleur)*/
void selection_sol(Solution *popu) {
    int pire_solution = popu[0].cout;
    double r = rand_double();
    int r_rang_indiv = rand_int(NB_INDIV);
    int rang_pire_solution = 0;

    for(int i=0; i< NB_INDIV; i++){
        int cout_actuel=popu[i].cout;

        if (cout_actuel > pire_solution){
            pire_solution = cout_actuel;
            rang_pire_solution = i;
        }
    }

    // si la proba est inferieur a PROBA_SELEC on supprime la solution et on décale toute les autre solution d'après
    if (r <= PROBA_SELEC){
        for(int j = rang_pire_solution; j < NB_INDIV -  1; j++){
            popu[j] = popu[j+1];
        }
    }

    else {
        for(int j = r_rang_indiv; j < NB_INDIV - 1; j++){
            popu[j] = popu[j+1];
        }
    }
}

/* -crée une population initial de solution (génération 0)
   -puis crée d autre d autre génération à partir de la génération précédente a l'aide des fonctions croisement, selection, et mutation */
void algo_genetique() {
    int cout_actuel;
    int nb_indiv_croisement = (int)(PROBA_CROIS * NB_INDIV);

    /* création de la premiere population */
    for (int k = 0; k < NB_INDIV; k++){
        pop[k]=init_solution();

        if (k == 0){
            best.cout = evaluer_cout(&pop[0]);
            best = pop[0];
        }

        // appel de la fonction evalué cout et le comparé au meilleur cout
        else{
            pop[k].cout = evaluer_cout(&pop[k]);
            int cout_actuel = pop[k].cout;
            if (cout_actuel < best.cout){
                best = pop[k];
            }  
        }
    }

    printf("le meilleur cout de la generation 0 est %d \n",best.cout);

    // création des autres générations 
    for (int gen = 1; gen < NB_GEN; gen++){

        // utilisation de la fonction croisement 
        for (int j = 0; j < nb_indiv_croisement; j++){
            int position_indiv_1 = rand_int(NB_INDIV);
            int position_indiv2 = rand_int(NB_INDIV);

            // si les positions des individu 1 et 2 sont les mêmes il faut changer la position de l'individu 2 
            while(position_indiv2 == position_indiv_1){
                position_indiv2 = rand_int(NB_INDIV);
            }

            pop[NB_INDIV] = croisement_sol(&pop[position_indiv_1], &pop[position_indiv2]);

            // . Évaluer le coût du nouvel enfant 
            pop[NB_INDIV].cout = evaluer_cout(&pop[NB_INDIV]);

            if (pop[NB_INDIV].cout < best.cout){
                best = pop[NB_INDIV];
            }

            NB_INDIV = NB_INDIV + 1;
        }

        // utilisation de la fonction selection 
        for (int a = 0; a < nb_indiv_croisement; a++){
            selection_sol(pop);
            NB_INDIV = NB_INDIV - 1;
        } 

        //utilisation de la fonction mutation 
        for(int t = 0; t <= (int)(PROBA_MUT * NB_INDIV); t++){
            int position_indiv3 = rand_int(NB_INDIV);
            mutation_sol(&pop[position_indiv3]);
        }

        printf("le cout de la meilleur solution de la génération %d est %d \n", gen, best.cout);
    } 

    return;
}

// fonctionne pas 
void afficher_resultats(){
    printf("Le cout de la meilleur solution est %d et la solution est \n", best.cout);

    for(int u = 0; u < best.n; u++){
        int type_op = best.ops[u];
        int position = best.rang[u];
        
        if(type_op == CHANGER){
            char res = mol_vers_char(best.molecule_modifie[u]);
            printf("Changement en %c a l'indice %d\n", res, position);
        }

        else if(type_op == PERMUTER){
            printf("Permutation entre l'indice %d et %d\n", position, position + 1);
        }

        else if(type_op == EFFACER){
            char res = mol_vers_char(best.molecule_modifie[u]);
            printf("Suppression de %c a l'indice %d\n", res, position);
        }

        else if(type_op == INSERER){
            char res = mol_vers_char(best.molecule_modifie[u]);
            printf("Insertion de %c a l'indice %d\n", res, position);
        }
    }
}


/* fonction principal */
int main() {
    srand((unsigned int)time(NULL));
    lire_entree("fichier_entrer.txt");
    lire_parametres("fichier_parametre.txt");

    algo_genetique();
    afficher_resultats();

    return 0;
}
