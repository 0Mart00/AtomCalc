#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>

#define AV 15.56
#define AS 17.23
#define AC 0.697
#define AA 23.285
#define AP 12.0

#define A_MAX 300
#define Z_MAX 120
#define MAX_RECORDS 40000
#define PAGE_SIZE 100

// Fizikai állandók a sugárszámításhoz
#define R0_CONST 1.25 // femtométer (fm)

typedef struct {
    double total_binding_energy;
    double binding_energy_per_nucleon;
    double volume_term;
    double surface_term;
    double coulomb_term;
    double asymmetry_term;
    double pairing_term;
    double nuclear_radius;
} NuclearData;
#define MAX_RECORDS 40000

// Adatstruktúra a táblázat sorainak tárolásához
typedef struct {
    int A;
    int Z;
    int N;
    double eb;
    double eb_per_a;
    double z_0;
    char status[32];
} NuclearRecord;

// Globális adatbázis tömb és számláló
NuclearRecord database[MAX_RECORDS];
int record_count = 0;

// Sztring kisbetűssé alakítása a kereséshez
void to_lowercase(char *dest, const char *src) {
    int i = 0;
    while (src[i]) {
        dest[i] = tolower((unsigned char)src[i]);
        i++;
    }
    dest[i] = '\0';
}

// Elemző és generáló motor
void generate_database() {
    record_count = 0;
    for (int A = 1; A <= A_MAX; A++) {
        double Z_0 = (double)A / (2.0 + (AC / (2.0 * AA)) * pow((double)A, 2.0 / 3.0));
        
        for (int Z = 1; Z <= Z_MAX && Z < A; Z++) {
            if (Z <= 0 || Z >= A) continue;
            
            double a = (double)A;
            double z = (double)Z;
            double n = a - z;
            
            double ev = AV * a;
            double es = -AS * pow(a, 2.0 / 3.0);
            double ec = -AC * (z * (z - 1.0)) / pow(a, 1.0 / 3.0);
            double ea = -AA * pow(a - 2.0 * z, 2.0) / a;
            
            double ep = 0.0;
            if (A % 2 == 0) {
                if (Z % 2 == 0 && (int)n % 2 == 0) ep = AP / sqrt(a);
                else ep = -AP / sqrt(a);
            }
            
            double eb = ev + es + ec + ea + ep;
            if (eb <= 0.0) continue; // Csak kötött állapotúak
            
            // Rekord feltöltése
            NuclearRecord *r = &database[record_count];
            r->A = A;
            r->Z = Z;
            r->N = (int)n;
            r->eb = eb;
            r->eb_per_a = eb / a;
            r->z_0 = Z_0;
            
            double fission_criterion = (z * z) / a;
            if (fission_criterion >= 49.0) {
                strcpy(r->status, "INSTABIL (Hasadas)");
            } else if (A > 208) {
                strcpy(r->status, "INSTABIL (Alfa)");
            } else if (fabs(z - Z_0) < 0.5) {
                strcpy(r->status, "STABIL");
            } else if ((z - Z_0) < -0.5) {
                strcpy(r->status, "INSTABIL (Beta-)");
            } else {
                strcpy(r->status, "INSTABIL (Beta+/EC)");
            }
            
            record_count++;
            if (record_count >= MAX_RECORDS) return;
        }
    }
}

// Táblázat fejléc
void print_header() {
    printf("\n%-5s | %-5s | %-5s | %-12s | %-12s | %-8s | %-20s\n", 
           "A", "Z", "N", "E_B (MeV)", "E_B/A (MeV)", "Z_0", "Stabilitasi statusz");
    printf("-----------------------------------------------------------------------------------------\n");
}

// Rekord kiírása
void print_record(const NuclearRecord *r) {
    printf("%-5d | %-5d | %-5d | %-12.4f | %-12.4f | %-8.2f | %-20s\n", 
           r->A, r->Z, r->N, r->eb, r->eb_per_a, r->z_0, r->status);
}
NuclearData calculate_binding_energy(int Z, int A) {
    NuclearData data;
    int N = A - Z;
    double a_double = (double)A;
    double z_double = (double)Z;

    // 1. Volumentag
    data.volume_term = AV * a_double;

    // 2. Felületi tag
    data.surface_term = -AS * pow(a_double, 2.0 / 3.0);

    // 3. Coulomb-tag (Z*(Z-1) korrekcióval)
    if (Z > 1) {
        data.coulomb_term = -AC * (z_double * (z_double - 1.0)) / pow(a_double, 1.0 / 3.0);
    } else {
        data.coulomb_term = 0.0;
    }

    // 4. Aszimmetria-tag
    data.asymmetry_term = -AA * pow(a_double - 2.0 * z_double, 2.0) / a_double;

    // 5. Párosítási tag (delta) meghatározása
    if (A % 2 != 0) {
        data.pairing_term = 0.0; // Páratlan tömegszám
    } else {
        if (Z % 2 == 0 && N % 2 == 0) {
            data.pairing_term = AP / sqrt(a_double);  // Páros-páros mag
        } else {
            data.pairing_term = -AP / sqrt(a_double); // Páratlan-páratlan mag
        }
    }

    // Teljes kötési energia szummazása
    data.total_binding_energy = data.volume_term + data.surface_term + 
                                data.coulomb_term + data.asymmetry_term + 
                                data.pairing_term;

    // Ha a számított érték negatívra futna (instabil/nem létező konfiguráció)
    if (data.total_binding_energy < 0 && A > 1) {
        data.total_binding_energy = 0.0;
    }

    data.binding_energy_per_nucleon = data.total_binding_energy / a_double;
    data.nuclear_radius = R0_CONST * pow(a_double, 1.0 / 3.0);

    return data;
}
void check_stability(int Z, int A) {
    double z_actual = (double)Z;
    double a_double = (double)A;
    
    // 1. Optimális protonszám (Z_0) kiszámítása az adott A-hoz
    double Z_0 = a_double / (2.0 + (AC / (2.0 * AA)) * pow(a_double, 2.0 / 3.0));
    
    printf("Mag: Z=%d, A=%d. Az ideális (legstabilabb) protonszám ehhez a tömeghez: Z_0 = %.2f\n", Z, A, Z_0);
    
    // 2. Spontán hasadási határ ellenőrzése
    if ((z_actual * z_actual) / a_double >= 49.0) {
        printf("  -> Állapot: Szupernehéz mag, instabil spontán maghasadással szemben.\n");
        return;
    }
    
    // 3. Alfa-bomlási hajlam nehéz magoknál (empirikus határ)
    if (A > 208) {
        printf("  -> Állapot: Nehéz mag, instabil Alfa-bomlással (vagy hasadással) szemben.\n");
        return;
    }
    
    // 4. Béta-stabilitás ellenőrzése (Z és Z_0 eltérése alapján, egységnyi tűréshatárral)
    double diff = z_actual - Z_0;
    
    if (fabs(diff) < 0.5) {
        printf("  -> Állapot: STABIL mag (a béta-stabilitási völgy alján van).\n");
    } else if (diff < -0.5) {
        printf("  -> Állapot: INSTABIL (Neutronfelesleg). Várható bomlás: Béta-mínusz (beta-).\n");
    } else {
        printf("  -> Állapot: INSTABIL (Protonfelesleg). Várható bomlás: Béta-plusz (beta+) vagy Elektronbefogás (EC).\n");
    }
}

// Bethe-Weizsäcker formula kötési energia számítás
double get_binding_energy(int Z, int A) {
    if (Z <= 0 || Z >= A) return 0.0;
    
    double a = (double)A;
    double z = (double)Z;
    double n = a - z;
    
    double ev = AV * a;
    double es = -AS * pow(a, 2.0 / 3.0);
    double ec = -AC * (z * (z - 1.0)) / pow(a, 1.0 / 3.0);
    double ea = -AA * pow(a - 2.0 * z, 2.0) / a;
    
    double ep = 0.0;
    if (A % 2 == 0) {
        if (Z % 2 == 0 && (int)n % 2 == 0) {
            ep = AP / sqrt(a);
        } else {
            ep = -AP / sqrt(a);
        }
    }
    
    double eb = ev + es + ec + ea + ep;
    return (eb > 0.0) ? eb : 0.0;
}

int main() {
    generate_database();
    
    char search_term[64];
    char search_lower[64];
    char status_lower[64];
    
    while (1) {
        printf("KERESO [STABIL, beta-, alfa, hasadas] vagy 'exit': ");
        if (fgets(search_term, sizeof(search_term), stdin) == NULL) break;
        
        search_term[strcspn(search_term, "\n")] = '\0';
        if (strcmp(search_term, "exit") == 0) break;
        if (strlen(search_term) == 0) continue;
        
        to_lowercase(search_lower, search_term);
        
        int matches = 0;
        int current_page_lines = 0;
        print_header();
        
        for (int i = 0; i < record_count; i++) {
            to_lowercase(status_lower, database[i].status);
            
            int is_match = 0;
            // Egzakt illeszkedés kezelése a "stabil" szóra külön
            if (strcmp(search_lower, "stabil") == 0) {
                if (strcmp(status_lower, "stabil") == 0) is_match = 1;
            } else {
                if (strstr(status_lower, search_lower) != NULL) is_match = 1;
            }
            
            if (is_match) {
                print_record(&database[i]);
                matches++;
                current_page_lines++;
                
                // Ha elértük a 100-as limitet, megállítjuk a kiírást gombnyomásig
                if (current_page_lines >= PAGE_SIZE) {
                    printf("\n--- [100 sor letelt. Nyomj ENTER-t a folytatashoz...] ---");
                    getchar(); 
                    print_header();
                    current_page_lines = 0;
                }
            }
        }
        
        printf("-----------------------------------------------------------------------------------------\n");
        printf("Osszes talalat a(z) '%s' szora: %d\n\n", search_term, matches);
    }
    
    return 0;
}
