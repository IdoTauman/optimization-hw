#include <stdbool.h>
#include <stdio.h>
#include <unistd.h>
#include <stdlib.h>
#include <sys/mman.h>
#include <sys/wait.h>
#include <string.h>
#include <stdint.h>

#define NUM_PROCS 32

typedef struct {
    int maxPrefixLen;
    int maxHammingScore;
    int maxHammingIndex;

    int letterCounts[27]; 
    int digitCounts[11];  
    
    int totalVowels;
    int sparseCount3;
    int sparseVowels;
    int sparseDigits;
    int positionsChecked;
    
    char _pad[64];
} __attribute__((aligned(64))) ProcessResult; 

typedef struct {
    ProcessResult procs[NUM_PROCS];
    
    int finalLetterCounts[27];
    int finalDigitCounts[11];
    int finalTotalVowels;
} SharedData;

SharedData *shm = NULL;

static uint8_t is_vowel_lut[256] = {0};
static uint8_t letter_offset_lut[256] = {0}; 
static uint8_t digit_offset_lut[256] = {0};   

static uint64_t pi_chunks[13]; 
static char pi_digits_raw[] = "3141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067";

void init_tables() {
    char *v = "aeiouAEIOU";
    for (int i=0; v[i]; i++) is_vowel_lut[(unsigned char)v[i]] = 1;

    for (int c=0; c<256; c++) {
        if (c >= 'a' && c <= 'z') letter_offset_lut[c] = c - 'a' + 1;
        else if (c >= 'A' && c <= 'Z') letter_offset_lut[c] = c - 'A' + 1;
        if (c >= '0' && c <= '9') digit_offset_lut[c] = c - '0' + 1;
    }

    memset(pi_chunks, 0, sizeof(pi_chunks));
    memcpy(pi_chunks, pi_digits_raw, 100);
}

#define MASK_7F 0x7F7F7F7F7F7F7F7FULL
#define DETECT_NULLS(x) (~((((x) & MASK_7F) + MASK_7F) | (x) | MASK_7F))
#define GET_MATCH_MARKER(val, pi_chunk) ((DETECT_NULLS((val) ^ (pi_chunk)) & 0x8080808080808080ULL) >> 7)

#define HORIZONTAL_SUM(x) (((x) * 0x0101010101010101ULL) >> 56)
#define LOAD64(ptr) (*(uint64_t*)(ptr))

#define TAIL_OUTPUT_MASK 0x0000000080808080ULL

void runFusedPi(char *start, char *end, ProcessResult *out) {
    int localMaxPrefix = 0;
    register int localMaxHamming = -1;
    int localBestIndex = -1;
    
    register char *stop = end - 100; 
    register char *ptr = start;
    register char pi_start = pi_digits_raw[0];

    uint64_t p0 = pi_chunks[0], p1 = pi_chunks[1], p2 = pi_chunks[2], p3 = pi_chunks[3];
    uint64_t p4 = pi_chunks[4], p5 = pi_chunks[5], p6 = pi_chunks[6], p7 = pi_chunks[7];
    uint64_t p8 = pi_chunks[8], p9 = pi_chunks[9], p10 = pi_chunks[10], p11 = pi_chunks[11], p12 = pi_chunks[12];

    while (ptr <= stop - 4) {
        for (int k = 0; k < 4; k++) {
            register char *curr = ptr + k;

            if (*curr == pi_start) {
                int p = 1;
                while (p < 100 && curr[p] == pi_digits_raw[p]) p++;
                if (p > localMaxPrefix) localMaxPrefix = p;
            }

            register uint64_t acc = 0;

            acc += GET_MATCH_MARKER(LOAD64(curr),      p0);
            acc += GET_MATCH_MARKER(LOAD64(curr + 8),  p1);
            acc += GET_MATCH_MARKER(LOAD64(curr + 16), p2);
            acc += GET_MATCH_MARKER(LOAD64(curr + 24), p3);
            acc += GET_MATCH_MARKER(LOAD64(curr + 32), p4);
            acc += GET_MATCH_MARKER(LOAD64(curr + 40), p5);
            acc += GET_MATCH_MARKER(LOAD64(curr + 48), p6);
            acc += GET_MATCH_MARKER(LOAD64(curr + 56), p7);
            acc += GET_MATCH_MARKER(LOAD64(curr + 64), p8);
            acc += GET_MATCH_MARKER(LOAD64(curr + 72), p9);
            acc += GET_MATCH_MARKER(LOAD64(curr + 80), p10);
            acc += GET_MATCH_MARKER(LOAD64(curr + 88), p11);
            
            uint64_t last_diff = LOAD64(curr + 96) ^ p12;
            uint64_t last_markers = DETECT_NULLS(last_diff);
            
            acc += ((last_markers & TAIL_OUTPUT_MASK) >> 7);

            int score = HORIZONTAL_SUM(acc);
            
            if (score > localMaxHamming) {
                localMaxHamming = score;
                localBestIndex = (int)(curr - start);
            }
        }
        ptr += 4;
    }

    while (ptr <= stop) {
        if (*ptr == pi_start) {
            int p = 1;
            while (p < 100 && ptr[p] == pi_digits_raw[p]) p++;
            if (p > localMaxPrefix) localMaxPrefix = p;
        }
        register uint64_t acc = 0;
        acc += GET_MATCH_MARKER(LOAD64(ptr), p0);
        acc += GET_MATCH_MARKER(LOAD64(ptr+8), p1);
        acc += GET_MATCH_MARKER(LOAD64(ptr+16), p2);
        acc += GET_MATCH_MARKER(LOAD64(ptr+24), p3); acc += GET_MATCH_MARKER(LOAD64(ptr+32), p4);
        acc += GET_MATCH_MARKER(LOAD64(ptr+40), p5); acc += GET_MATCH_MARKER(LOAD64(ptr+48), p6);
        acc += GET_MATCH_MARKER(LOAD64(ptr+56), p7); acc += GET_MATCH_MARKER(LOAD64(ptr+64), p8);
        acc += GET_MATCH_MARKER(LOAD64(ptr+72), p9); acc += GET_MATCH_MARKER(LOAD64(ptr+80), p10);
        acc += GET_MATCH_MARKER(LOAD64(ptr+88), p11); 
        
        uint64_t last_diff = LOAD64(ptr + 96) ^ p12;
        uint64_t last_markers = DETECT_NULLS(last_diff);
        acc += ((last_markers & TAIL_OUTPUT_MASK) >> 7);

        int score = HORIZONTAL_SUM(acc);
        if (score > localMaxHamming) {
            localMaxHamming = score;
            localBestIndex = (int)(ptr - start);
        }
        ptr++;
    }

    out->maxPrefixLen = localMaxPrefix;
    out->maxHammingScore = localMaxHamming;
    out->maxHammingIndex = localBestIndex;
}

void runVowels(char *start, char *end, ProcessResult *out) {
    int local_lCounts[27] = {0};
    int local_dCounts[11] = {0};
    register int localVowels = 0;

    register char *ptr = start;
    register int *lPtr = local_lCounts;
    register int *dPtr = local_dCounts;

    while (ptr <= end - 8) {
        unsigned char c0 = ptr[0], c1 = ptr[1], c2 = ptr[2], c3 = ptr[3];
        unsigned char c4 = ptr[4], c5 = ptr[5], c6 = ptr[6], c7 = ptr[7];

        lPtr[letter_offset_lut[c0]]++; dPtr[digit_offset_lut[c0]]++;
        lPtr[letter_offset_lut[c1]]++; dPtr[digit_offset_lut[c1]]++;
        lPtr[letter_offset_lut[c2]]++; dPtr[digit_offset_lut[c2]]++;
        lPtr[letter_offset_lut[c3]]++; dPtr[digit_offset_lut[c3]]++;
        lPtr[letter_offset_lut[c4]]++; dPtr[digit_offset_lut[c4]]++;
        lPtr[letter_offset_lut[c5]]++; dPtr[digit_offset_lut[c5]]++;
        lPtr[letter_offset_lut[c6]]++; dPtr[digit_offset_lut[c6]]++;
        lPtr[letter_offset_lut[c7]]++; dPtr[digit_offset_lut[c7]]++;

        localVowels += is_vowel_lut[c0] + is_vowel_lut[c1] + is_vowel_lut[c2] + is_vowel_lut[c3] +
                       is_vowel_lut[c4] + is_vowel_lut[c5] + is_vowel_lut[c6] + is_vowel_lut[c7];
        ptr += 8;
    }

    while (ptr < end) {
        unsigned char c = *ptr++;
        lPtr[letter_offset_lut[c]]++;
        dPtr[digit_offset_lut[c]]++;
        localVowels += is_vowel_lut[c];
    }
    
    for(int i=0; i<27; i++) out->letterCounts[i] = local_lCounts[i];
    for(int i=0; i<11; i++) out->digitCounts[i]  = local_dCounts[i];
    out->totalVowels = localVowels;
}

void runSparse(char *buf_start, char *my_start, char *my_end, ProcessResult *out) {
    long start_offset = my_start - buf_start;
    long remainder = start_offset % 1000;
    long first_index_offset = (remainder == 0) ? 0 : (1000 - remainder);
    
    register char *ptr = my_start + first_index_offset;

    int l_posChecked = 0;
    int l_s3 = 0;
    int l_sV = 0;
    int l_sD = 0;

    while (ptr < my_end) {
        unsigned char c = *ptr;
        l_posChecked++;
        if (c == '3') l_s3++;
        if (is_vowel_lut[c]) l_sV++;
        if (digit_offset_lut[c]) l_sD++;
        ptr += 1000;
    }

    out->positionsChecked = l_posChecked;
    out->sparseCount3 = l_s3;
    out->sparseVowels = l_sV;
    out->sparseDigits = l_sD;
}

int countVowels(char* buf, int size) {
    init_tables();
    shm = mmap(NULL, sizeof(SharedData), PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
    memset(shm, 0, sizeof(SharedData));
    
    for(int i=0; i<NUM_PROCS; i++) {
        shm->procs[i].maxHammingIndex = -1;
    }

    int chunk_size = size / NUM_PROCS;
    pid_t pid;
    int proc_id = -1;

    for (int i = 0; i < NUM_PROCS - 1; i++) {
        pid = fork();
        if (pid == 0) {
            proc_id = i;
            break; 
        }
    }

    if (proc_id == -1) {
        proc_id = NUM_PROCS - 1;
    }

    char *my_start = buf + (proc_id * chunk_size);
    char *my_end   = (proc_id == NUM_PROCS - 1) ? (buf + size) : (my_start + chunk_size);
    ProcessResult *my_out = &shm->procs[proc_id];

    runFusedPi(my_start, my_end, my_out);
    runVowels(my_start, my_end, my_out);
    runSparse(buf, my_start, my_end, my_out);

    if (proc_id != NUM_PROCS - 1) {
        exit(0);
    }

    for (int i = 0; i < NUM_PROCS - 1; i++) {
        wait(NULL);
    }

    int finalMaxPrefix = 0;
    int finalHammingScore = -1;
    int finalHammingIndex = -1;
    int posChecked = 0, s3 = 0, sV = 0, sD = 0;
    
    for (int i = 0; i < NUM_PROCS; i++) {
        ProcessResult *p = &shm->procs[i];
        
        if (p->maxPrefixLen > finalMaxPrefix) finalMaxPrefix = p->maxPrefixLen;

        if (p->maxHammingScore > finalHammingScore) {
            finalHammingScore = p->maxHammingScore;
            finalHammingIndex = p->maxHammingIndex;
            if (finalHammingIndex != -1) {
                finalHammingIndex += (i * chunk_size);
            }
        }

        shm->finalTotalVowels += p->totalVowels;
        posChecked += p->positionsChecked;
        s3 += p->sparseCount3;
        sV += p->sparseVowels;
        sD += p->sparseDigits;

        for(int k=1; k<=26; k++) shm->finalLetterCounts[k] += p->letterCounts[k];
        for(int k=1; k<=10; k++) shm->finalDigitCounts[k]  += p->digitCounts[k];
    }

    printf("Longest pi digit match found: %d characters\n", finalMaxPrefix);
    printf("=== Best Hamming Match to Pi (100 digits) ===\n");
    printf("Best index: %d\n", finalHammingIndex);
    printf("Hamming score: %d/100 matches\n", finalHammingScore);

    if (finalHammingIndex >= 0) {
        printf("Character-by-character comparison:\n");
        printf("Pi:  ");
        for (int j = 0; j < 100; j++) printf("%c", pi_digits_raw[j]);
        printf("\n");
        
        printf("Buf: ");
        for (int j = 0; j < 100; j++) printf("%c", buf[finalHammingIndex + j]);
        printf("\n");
        
        printf("     ");
        for (int j = 0; j < 100; j++) {
            if (buf[finalHammingIndex + j] == pi_digits_raw[j]) printf("^");
            else printf(" ");
        }
        printf("\n");
    }

    printf("Positions checked: %d\n", posChecked);
    printf("Count of '3' at addresses divisible by 1000: %d\n", s3);
    printf("Vowels at sparse addresses: %d\n", sV);
    printf("Digits at sparse addresses: %d\n", sD);

    return shm->finalTotalVowels;
}

int* getLetterCounts() { return &shm->finalLetterCounts[1]; }
int* getDigitCounts() { return &shm->finalDigitCounts[1]; }

void printAllStats(int vowelCount) {
    printf("Vowel count: %d, Letters: [", vowelCount);
    bool first = true;
    for (int i = 0; i < 26; i++) {
        int count = shm->finalLetterCounts[i+1];
        if (count > 0) {
            if (!first) printf(", ");
            printf("(%c,%d)", 'a' + i, count);
            first = false;
        }
    }
    printf("], Digits: [");
    first = true;
    for (int i = 0; i < 10; i++) {
        int count = shm->finalDigitCounts[i+1];
        if (count > 0) {
            if (!first) printf(", ");
            printf("(%d,%d)", i, count);
            first = false;
        }
    }
    printf("]\n");
}
