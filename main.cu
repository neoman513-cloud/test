#include "secp256k1.cuh"
#include <iostream>
#include <vector>
#include <string>
#include <iomanip>
#include <stdexcept>
#include <sstream>
#include <cstdint>
#include <fstream>
#include <stdint.h>
#include <curand_kernel.h>
#include <algorithm>
#include <random>
#include <inttypes.h>
#include <windows.h>
#include <bcrypt.h>
#include <chrono>
#include <thrust/sort.h>
#include <thrust/device_vector.h>
#include <thrust/host_vector.h>
#pragma comment(lib, "bcrypt.lib")
#pragma once

__device__ __host__ __forceinline__ uint8_t hex_char_to_byte(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return 0;
}


__device__ __host__ __device__ void hex_string_to_bytes(const char* hex_str, uint8_t* bytes, int num_bytes) {
    
    for (int i = 0; i < num_bytes; i++) {
        bytes[i] = (hex_char_to_byte(hex_str[i * 2]) << 4) | 
                   hex_char_to_byte(hex_str[i * 2 + 1]);
    }
}



__device__ __host__ void hex_to_bigint(const char* hex_str, BigInt* bigint) {
    
    
    for (int i = 0; i < 8; i++) {
        bigint->data[i] = 0;
    }
    
    int len = 0;
    while (hex_str[len] != '\0' && len < 64) len++;
    
    
    int word_idx = 0;
    int bit_offset = 0;
    
    for (int i = len - 1; i >= 0 && word_idx < 8; i--) {
        uint8_t val = hex_char_to_byte(hex_str[i]);
        
        bigint->data[word_idx] |= ((uint32_t)val << bit_offset);
        
        bit_offset += 4;
        if (bit_offset >= 32) {
            bit_offset = 0;
            word_idx++;
        }
    }
}


__device__ void bigint_to_hex(const BigInt* bigint, char* hex_str) {
    const char hex_chars[] = "0123456789abcdef";
    int idx = 0;
    bool leading_zero = true;
    
    
    
    for (int i = 7; i >= 0; i--) {
        for (int j = 28; j >= 0; j -= 4) {
            uint8_t nibble = (bigint->data[i] >> j) & 0xF;
            if (nibble != 0 || !leading_zero || (i == 0 && j == 0)) {
                hex_str[idx++] = hex_chars[nibble];
                leading_zero = false;
            }
        }
    }
    
    
    if (idx == 0) {
        hex_str[idx++] = '0';
    }
    
    hex_str[idx] = '\0';
}


__device__ __forceinline__ void byte_to_hex(uint8_t byte, char* out) {
    const char hex_chars[] = "0123456789abcdef";
    out[0] = hex_chars[(byte >> 4) & 0xF];
    out[1] = hex_chars[byte & 0xF];
}

__device__ void hash160_to_hex(uint8_t* hash, char* hex_str) {
    
    for (int i = 0; i < 20; i++) {
        byte_to_hex(hash[i], &hex_str[i * 2]);
    }
    hex_str[40] = '\0';
}


__device__ __forceinline__ bool compare_hash160_fast(const uint8_t* hash1, const uint8_t* hash2) {
    uint64_t a1, a2, b1, b2;
    uint32_t c1, c2;
    
    memcpy(&a1, hash1, 8);
    memcpy(&a2, hash1 + 8, 8);
    memcpy(&c1, hash1 + 16, 4);

    memcpy(&b1, hash2, 8);
    memcpy(&b2, hash2 + 8, 8);
    memcpy(&c2, hash2 + 16, 4);

    return (a1 == b1) && (a2 == b2) && (c1 == c2);
}

__device__ void hash160_to_hex(const uint8_t *hash, char *out_hex) {
    const char hex_chars[] = "0123456789abcdef";
    for (int i = 0; i < 20; ++i) {
        out_hex[i * 2]     = hex_chars[hash[i] >> 4];
        out_hex[i * 2 + 1] = hex_chars[hash[i] & 0x0F];
    }
    out_hex[40] = '\0';
}

__device__ void bigint_increment(BigInt* a) {
    
    uint64_t carry = 1;
    
    
    for (int i = 0; i < 4; ++i) {
        uint64_t sum = a->data[i] + carry;
        carry = (sum < a->data[i]) ? 1 : 0;  
        a->data[i] = sum;
        
        if (carry == 0) break;  
    }
}

__device__ void generate_random_in_range(BigInt* result, curandStatePhilox4_32_10_t* state, 
                                         const BigInt* min_val, const BigInt* max_val) {
    
    BigInt range;
    
    bool borrow = false;
    
    for (int i = 0; i < BIGINT_WORDS; ++i) {
        uint64_t diff = (uint64_t)max_val->data[i] - (uint64_t)min_val->data[i] - (borrow ? 1 : 0);
        range.data[i] = (uint32_t)diff;
        borrow = (diff > 0xFFFFFFFFULL);
    }
    
    
    BigInt random;
    
    for (int w = 0; w < BIGINT_WORDS; w += 4) {
        uint4 r = curand4(state);
        if (w + 0 < BIGINT_WORDS) random.data[w + 0] = r.x;
        if (w + 1 < BIGINT_WORDS) random.data[w + 1] = r.y;
        if (w + 2 < BIGINT_WORDS) random.data[w + 2] = r.z;
        if (w + 3 < BIGINT_WORDS) random.data[w + 3] = r.w;
    }
    
    
    int highest_word = BIGINT_WORDS - 1;
    
    while (highest_word >= 0 && range.data[highest_word] == 0) {
        highest_word--;
    }
    
    if (highest_word >= 0) {
        
        uint32_t mask = range.data[highest_word];
        mask |= mask >> 1;
        mask |= mask >> 2;
        mask |= mask >> 4;
        mask |= mask >> 8;
        mask |= mask >> 16;
        
        
        asm volatile ("and.b32 %0, %1, %2;" 
                     : "=r"(random.data[highest_word]) 
                     : "r"(random.data[highest_word]), "r"(mask));
        
        
        
        for (int i = highest_word + 1; i < BIGINT_WORDS; ++i) {
            asm volatile ("mov.b32 %0, 0;" : "=r"(random.data[i]));
        }
        
        
        bool greater = false;
        
        for (int i = BIGINT_WORDS - 1; i >= 0; --i) {
            if (random.data[i] > range.data[i]) {
                greater = true;
                break;
            } else if (random.data[i] < range.data[i]) {
                break;
            }
        }
        
        
        if (greater) {
            
            for (int i = 0; i < BIGINT_WORDS; ++i) {
                uint32_t divisor = range.data[i] + 1;
                if (divisor != 0) {  
                    asm volatile ("rem.u32 %0, %1, %2;" 
                                 : "=r"(random.data[i]) 
                                 : "r"(random.data[i]), "r"(divisor));
                }
                
            }
        }
    }
    
    
    for (int i = 0; i < BIGINT_WORDS; ++i) {
        uint32_t r_word = random.data[i];
        uint32_t min_word = min_val->data[i];
        
        if (i == 0) {
            
            asm volatile ("add.cc.u32 %0, %1, %2;" 
                         : "=r"(result->data[0]) 
                         : "r"(r_word), "r"(min_word));
        } else if (i == BIGINT_WORDS - 1) {
            
            asm volatile ("addc.u32 %0, %1, %2;" 
                         : "=r"(result->data[i]) 
                         : "r"(r_word), "r"(min_word));
        } else {
            
            asm volatile ("addc.cc.u32 %0, %1, %2;" 
                         : "=r"(result->data[i]) 
                         : "r"(r_word), "r"(min_word));
        }
    }
}
__constant__ BigInt d_min_bigint;
__constant__ BigInt d_max_bigint;
__constant__ uint8_t d_target[20];

__device__ volatile int g_found = 0;
__device__ char g_found_hex[65] = {0};
__device__ char g_found_hash160[41] = {0};


// Constants for BSGS
#define BSGS_TABLE_BITS 28                 // 2^20 = ~1M entries
#define BSGS_TABLE_SIZE (1U << BSGS_TABLE_BITS)

// Device memory for BSGS
__device__ BabyEntry* g_baby_table;           // Sorted baby step table
__device__ uint32_t g_baby_table_size;
__device__ ECPointJac g_target_Q;             // Target public key
__device__ ECPointJac g_neg_mG;               // Precomputed -m*G
__device__ ECPointJac g_Q_minus_min;          // Q - min*G (adjusted target)

// Host-side pointers
BabyEntry* h_baby_table_ptr = nullptr;

// ============================================================
// Parse public key from hex (compressed or uncompressed)
// ============================================================
// Host-side modular arithmetic for point decompression
__host__ void cpu_mul_mod(BigInt* res, const BigInt* a, const BigInt* b, const BigInt* p) {
    uint64_t product[16] = {0};
    
    // Multiply
    for (int i = 0; i < 8; i++) {
        uint64_t carry = 0;
        for (int j = 0; j < 8; j++) {
            uint64_t prod = (uint64_t)a->data[i] * b->data[j] + product[i+j] + carry;
            product[i+j] = (uint32_t)prod;
            carry = prod >> 32;
        }
        product[i+8] = carry;
    }
    
    // Barrett reduction for secp256k1
    // p = 2^256 - 2^32 - 977
    for (int i = 15; i >= 8; i--) {
        if (product[i] == 0) continue;
        
        uint64_t hi = product[i];
        product[i] = 0;
        
        // Multiply by 2^32 + 977 and add to lower part
        uint64_t carry = 0;
        for (int j = 0; j < 8; j++) {
            uint64_t add_val = 0;
            if (j == 0) add_val = hi * 977;
            if (j == 1) add_val += hi;
            if (i - 8 + j < 16) {
                uint64_t sum = product[i-8+j] + add_val + carry;
                product[i-8+j] = (uint32_t)sum;
                carry = sum >> 32;
            }
        }
    }
    
    // Final reduction
    for (int i = 0; i < 8; i++) res->data[i] = (uint32_t)product[i];
    
    // Subtract p if needed
    bool greater = false;
    const uint32_t p_data[8] = {0xFFFFFC2F, 0xFFFFFFFE, 0xFFFFFFFF, 0xFFFFFFFF,
                                 0xFFFFFFFF, 0xFFFFFFFF, 0xFFFFFFFF, 0xFFFFFFFF};
    for (int i = 7; i >= 0; i--) {
        if (res->data[i] > p_data[i]) { greater = true; break; }
        if (res->data[i] < p_data[i]) break;
    }
    
    if (greater) {
        uint64_t borrow = 0;
        for (int i = 0; i < 8; i++) {
            uint64_t diff = (uint64_t)res->data[i] - p_data[i] - borrow;
            res->data[i] = (uint32_t)diff;
            borrow = (diff >> 63) & 1;
        }
    }
}

__host__ void cpu_add_mod(BigInt* res, const BigInt* a, const BigInt* b, const BigInt* p) {
    uint64_t carry = 0;
    for (int i = 0; i < 8; i++) {
        uint64_t sum = (uint64_t)a->data[i] + b->data[i] + carry;
        res->data[i] = (uint32_t)sum;
        carry = sum >> 32;
    }
    
    // Subtract p if needed
    const uint32_t p_data[8] = {0xFFFFFC2F, 0xFFFFFFFE, 0xFFFFFFFF, 0xFFFFFFFF,
                                 0xFFFFFFFF, 0xFFFFFFFF, 0xFFFFFFFF, 0xFFFFFFFF};
    bool greater = (carry > 0);
    if (!greater) {
        for (int i = 7; i >= 0; i--) {
            if (res->data[i] > p_data[i]) { greater = true; break; }
            if (res->data[i] < p_data[i]) break;
        }
    }
    
    if (greater) {
        uint64_t borrow = 0;
        for (int i = 0; i < 8; i++) {
            uint64_t diff = (uint64_t)res->data[i] - p_data[i] - borrow;
            res->data[i] = (uint32_t)diff;
            borrow = (diff >> 63) & 1;
        }
    }
}

// Modular exponentiation for sqrt: a^exp mod p
__host__ void cpu_mod_exp(BigInt* res, const BigInt* base, const BigInt* exp, const BigInt* p) {
    BigInt result, b;
    init_bigint(&result, 1);
    memcpy(&b, base, sizeof(BigInt));
    
    for (int i = 0; i < 256; i++) {
        int word = i / 32;
        int bit = i % 32;
        
        if ((exp->data[word] >> bit) & 1) {
            cpu_mul_mod(&result, &result, &b, p);
        }
        cpu_mul_mod(&b, &b, &b, p);
    }
    
    memcpy(res, &result, sizeof(BigInt));
}

// Compute modular square root using Tonelli-Shanks for secp256k1
// For secp256k1: p ≡ 3 (mod 4), so sqrt(a) = a^((p+1)/4) mod p
__host__ void cpu_mod_sqrt(BigInt* res, const BigInt* a, const BigInt* p) {
    // (p + 1) / 4 for secp256k1
    // p = FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
    // (p+1)/4 = 3FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFBFFFFF0C
    BigInt exp;
    exp.data[0] = 0xBFFFFF0C;
    exp.data[1] = 0xFFFFFFFF;
    exp.data[2] = 0xFFFFFFFF;
    exp.data[3] = 0xFFFFFFFF;
    exp.data[4] = 0xFFFFFFFF;
    exp.data[5] = 0xFFFFFFFF;
    exp.data[6] = 0xFFFFFFFF;
    exp.data[7] = 0x3FFFFFFF;
    
    cpu_mod_exp(res, a, &exp, p);
}

// Decompress public key: compute Y from X
__host__ void decompress_pubkey(const BigInt* x, uint8_t parity, BigInt* y, const BigInt* p) {
    BigInt x2, x3, y2, seven;
    
    // y² = x³ + 7
    cpu_mul_mod(&x2, x, x, p);           // x²
    cpu_mul_mod(&x3, &x2, x, p);         // x³
    init_bigint(&seven, 7);
    cpu_add_mod(&y2, &x3, &seven, p);    // x³ + 7
    
    // y = sqrt(y²)
    cpu_mod_sqrt(y, &y2, p);
    
    // Check parity and negate if needed
    if ((y->data[0] & 1) != parity) {
        // y = p - y
        cpu_u256Sub(y, p, y);
    }
}

__host__ void parse_pubkey_hex(const char* hex, ECPoint* point) {
    int len = strlen(hex);
    
    BigInt p;
    p.data[0] = 0xFFFFFC2F; p.data[1] = 0xFFFFFFFE;
    p.data[2] = 0xFFFFFFFF; p.data[3] = 0xFFFFFFFF;
    p.data[4] = 0xFFFFFFFF; p.data[5] = 0xFFFFFFFF;
    p.data[6] = 0xFFFFFFFF; p.data[7] = 0xFFFFFFFF;
    
    if (len == 66) {  // Compressed: 02/03 + 32 bytes X
        uint8_t prefix = (hex_char_to_byte(hex[0]) << 4) | hex_char_to_byte(hex[1]);
        uint8_t parity = prefix - 0x02;  // 0 for even (02), 1 for odd (03)
        
        // Parse X coordinate
        for (int i = 0; i < 8; i++) {
            uint32_t word = 0;
            for (int j = 0; j < 8; j++) {
                int idx = 2 + (7 - i) * 8 + j;
                word = (word << 4) | hex_char_to_byte(hex[idx]);
            }
            point->x.data[i] = word;
        }
        
        // Decompress Y
        decompress_pubkey(&point->x, parity, &point->y, &p);
        point->infinity = false;
        
        printf("Decompressed public key successfully\n");
        
    } else if (len == 130) {  // Uncompressed: 04 + 32 bytes X + 32 bytes Y
        // Parse X
        for (int i = 0; i < 8; i++) {
            uint32_t word = 0;
            for (int j = 0; j < 8; j++) {
                int idx = 2 + (7 - i) * 8 + j;
                word = (word << 4) | hex_char_to_byte(hex[idx]);
            }
            point->x.data[i] = word;
        }
        
        // Parse Y
        for (int i = 0; i < 8; i++) {
            uint32_t word = 0;
            for (int j = 0; j < 8; j++) {
                int idx = 66 + (7 - i) * 8 + j;
                word = (word << 4) | hex_char_to_byte(hex[idx]);
            }
            point->y.data[i] = word;
        }
        
        point->infinity = false;
    }
}


// ============================================================
// Kernel: Build baby step table
// ============================================================
__global__ void bsgs_build_table_kernel(BabyEntry* table, uint32_t table_size) {
    uint32_t tid = blockIdx.x * blockDim.x + threadIdx.x;
    uint32_t stride = blockDim.x * gridDim.x;
    
    for (uint32_t i = tid; i < table_size; i += stride) {
        ECPointJac point;
        BabyEntry entry;
        
        bsgs_compute_baby_step(&point, &entry, i);
        table[i] = entry;
    }
}

// ============================================================
// Kernel: Precompute Q - min*G and -m*G
// ============================================================
__global__ void bsgs_precompute_kernel(uint32_t table_size) {
    if (threadIdx.x == 0 && blockIdx.x == 0) {
        // Compute min * G
        ECPointJac min_G;
        scalar_multiply_multi_base_jac(&min_G, &d_min_bigint);
        
        // Compute -min * G
        ECPointJac neg_min_G;
        bsgs_negate_point_jac(&neg_min_G, &min_G);
        
        // Compute Q - min*G
        add_point_jac(&g_Q_minus_min, &g_target_Q, &neg_min_G);
        
        // Compute -m*G (for giant steps)
        bsgs_compute_neg_mG(&g_neg_mG, table_size);
        
        g_baby_table_size = table_size;
    }
}
// Add these helper functions to your secp256k1.cuh file

// Device versions (can use PTX)
__device__ void bigint_mul_scalar(BigInt* result, const BigInt* a, uint32_t scalar) {
    uint64_t carry = 0;
    
    for (int i = 0; i < BIGINT_WORDS; i++) {
        uint64_t prod = (uint64_t)a->data[i] * scalar + carry;
        result->data[i] = (uint32_t)prod;
        carry = prod >> 32;
    }
}

__device__ void bigint_div_scalar(BigInt* quotient, BigInt* remainder, 
                                   const BigInt* dividend, uint32_t divisor) {
    uint64_t rem = 0;
    
    for (int i = BIGINT_WORDS - 1; i >= 0; i--) {
        uint64_t temp = (rem << 32) | dividend->data[i];
        quotient->data[i] = (uint32_t)(temp / divisor);
        rem = temp % divisor;
    }
    
    if (remainder) {
        init_bigint(remainder, (uint32_t)rem);
    }
}

__device__ void bigint_add_u64(BigInt* result, const BigInt* a, uint64_t b) {
    uint64_t carry = b;
    
    for (int i = 0; i < BIGINT_WORDS && carry != 0; i++) {
        uint64_t sum = (uint64_t)a->data[i] + carry;
        result->data[i] = (uint32_t)sum;
        carry = sum >> 32;
    }
    
    if (result != a) {
        for (int i = 0; i < BIGINT_WORDS; i++) {
            if (carry == 0 || i >= 2) {
                result->data[i] = a->data[i];
            }
        }
    }
}

__device__ void uint64_to_bigint(BigInt* result, uint64_t value) {
    init_bigint(result, 0);
    result->data[0] = (uint32_t)(value);
    result->data[1] = (uint32_t)(value >> 32);
}

// Host versions (no PTX, pure C++)
__host__ void host_bigint_mul_scalar(BigInt* result, const BigInt* a, uint32_t scalar) {
    uint64_t carry = 0;
    
    for (int i = 0; i < BIGINT_WORDS; i++) {
        uint64_t prod = (uint64_t)a->data[i] * scalar + carry;
        result->data[i] = (uint32_t)prod;
        carry = prod >> 32;
    }
}

__host__ void host_bigint_div_scalar(BigInt* quotient, BigInt* remainder, 
                                      const BigInt* dividend, uint32_t divisor) {
    uint64_t rem = 0;
    
    for (int i = BIGINT_WORDS - 1; i >= 0; i--) {
        uint64_t temp = (rem << 32) | dividend->data[i];
        quotient->data[i] = (uint32_t)(temp / divisor);
        rem = temp % divisor;
    }
    
    if (remainder) {
        init_bigint(remainder, (uint32_t)rem);
    }
}

__host__ void host_bigint_add(BigInt* result, const BigInt* a, const BigInt* b) {
    uint64_t carry = 0;
    
    for (int i = 0; i < BIGINT_WORDS; i++) {
        uint64_t sum = (uint64_t)a->data[i] + b->data[i] + carry;
        result->data[i] = (uint32_t)sum;
        carry = sum >> 32;
    }
}

__host__ void host_bigint_add_u64(BigInt* result, const BigInt* a, uint64_t b) {
    uint64_t carry = b;
    
    for (int i = 0; i < BIGINT_WORDS; i++) {
        uint64_t sum = (uint64_t)a->data[i] + carry;
        result->data[i] = (uint32_t)sum;
        carry = sum >> 32;
        if (carry == 0 && i < BIGINT_WORDS - 1) {
            for (int j = i + 1; j < BIGINT_WORDS; j++) {
                result->data[j] = a->data[j];
            }
            break;
        }
    }
}

__host__ void host_uint64_to_bigint(BigInt* result, uint64_t value) {
    init_bigint(result, 0);
    result->data[0] = (uint32_t)(value);
    result->data[1] = (uint32_t)(value >> 32);
}

__host__ int host_compare_bigint(const BigInt* a, const BigInt* b) {
    for (int i = BIGINT_WORDS - 1; i >= 0; i--) {
        if (a->data[i] > b->data[i]) return 1;
        if (a->data[i] < b->data[i]) return -1;
    }
    return 0;
}

__host__ int host_bigint_bit_length(const BigInt* a) {
    for (int i = BIGINT_WORDS - 1; i >= 0; i--) {
        if (a->data[i] != 0) {
            // Count leading zeros
            uint32_t val = a->data[i];
            int lz = 0;
            if (val == 0) return 0;
            while ((val & 0x80000000) == 0) {
                lz++;
                val <<= 1;
            }
            return i * 32 + 32 - lz;
        }
    }
    return 0;
}

// Helper to print BigInt in decimal (approximate for very large numbers)
void print_bigint_approx(const char* label, const BigInt* value) {
    printf("%s: 0x", label);
    bool leading = true;
    for (int i = BIGINT_WORDS - 1; i >= 0; i--) {
        if (value->data[i] != 0 || !leading || i == 0) {
            if (leading) {
                printf("%x", value->data[i]);
                leading = false;
            } else {
                printf("%08x", value->data[i]);
            }
        }
    }
    printf("\n");
}

// Calculate 2^bits
void bigint_pow2(BigInt* result, int bits) {
    init_bigint(result, 0);
    int word_idx = bits / 32;
    int bit_idx = bits % 32;
    
    if (word_idx < BIGINT_WORDS) {
        result->data[word_idx] = 1U << bit_idx;
    }
}

__host__ bool host_bigint_is_zero(const BigInt* a) {
    for (int i = 0; i < BIGINT_WORDS; i++) {
        if (a->data[i] != 0) return false;
    }
    return true;
}
// Random BSGS Search with 256-bit support
// Replace the distributed_bsgs_256 kernel and run_bsgs_with_pubkey function

// Device function: Generate random 256-bit BigInt using curand
__device__ void generate_random_bigint(BigInt* result, curandStatePhilox4_32_10_t* state) {
    for (int w = 0; w < BIGINT_WORDS; w += 4) {
        uint4 r = curand4(state);
        if (w + 0 < BIGINT_WORDS) result->data[w + 0] = r.x;
        if (w + 1 < BIGINT_WORDS) result->data[w + 1] = r.y;
        if (w + 2 < BIGINT_WORDS) result->data[w + 2] = r.z;
        if (w + 3 < BIGINT_WORDS) result->data[w + 3] = r.w;
    }
}

// Device function: Reduce BigInt modulo a value (for range limiting)
// result = value % modulus (works for 256-bit values)
__device__ void bigint_mod(BigInt* result, const BigInt* value, const BigInt* modulus) {
    // Simple reduction: if value >= modulus, subtract
    // For random sampling, we use rejection + masking approach
    BigInt temp;
    copy_bigint(&temp, value);
    
    // Find highest set bit in modulus
    int mod_bits = 0;
    for (int i = BIGINT_WORDS - 1; i >= 0; i--) {
        if (modulus->data[i] != 0) {
            uint32_t v = modulus->data[i];
            mod_bits = i * 32;
            while (v) { mod_bits++; v >>= 1; }
            break;
        }
    }
    
    // Mask to mod_bits
    int mask_word = mod_bits / 32;
    int mask_bit = mod_bits % 32;
    
    for (int i = mask_word + 1; i < BIGINT_WORDS; i++) {
        temp.data[i] = 0;
    }
    if (mask_word < BIGINT_WORDS && mask_bit > 0) {
        temp.data[mask_word] &= ((1U << mask_bit) - 1);
    }
    
    // If still >= modulus, use simple subtraction loop
    while (compare_bigint(&temp, modulus) >= 0) {
        ptx_u256Sub(&temp, &temp, modulus);
    }
    
    copy_bigint(result, &temp);
}

// Device function: Generate random BigInt in range [0, max_val)
__device__ void generate_random_in_range_256(BigInt* result, 
                                              curandStatePhilox4_32_10_t* state,
                                              const BigInt* max_val) {
    BigInt random;
    generate_random_bigint(&random, state);
    bigint_mod(result, &random, max_val);
}

// Constant for total giant steps (calculated on host)
__constant__ BigInt d_total_giants;
// ============================================================
// FIX: Full BigInt multiplication for giant_idx * baby_size
// ============================================================

// Device function: Multiply two BigInts (256-bit × 256-bit -> 256-bit with truncation)
__device__ void bigint_mul_bigint(BigInt* result, const BigInt* a, const BigInt* b) {
    uint64_t temp[BIGINT_WORDS] = {0};
    
    // Schoolbook multiplication (only compute lower 256 bits)
    for (int i = 0; i < BIGINT_WORDS; i++) {
        uint64_t carry = 0;
        for (int j = 0; j < BIGINT_WORDS - i; j++) {
            uint64_t prod = (uint64_t)a->data[i] * b->data[j] + temp[i + j] + carry;
            temp[i + j] = prod & 0xFFFFFFFFULL;
            carry = prod >> 32;
        }
    }
    
    for (int i = 0; i < BIGINT_WORDS; i++) {
        result->data[i] = (uint32_t)temp[i];
    }
}

// Device function: Multiply BigInt by uint64_t (handles baby_size up to 2^64)
__device__ void bigint_mul_u64(BigInt* result, const BigInt* a, uint64_t scalar) {
    uint32_t lo = (uint32_t)scalar;
    uint32_t hi = (uint32_t)(scalar >> 32);
    
    if (hi == 0) {
        // Simple case: 32-bit scalar
        uint64_t carry = 0;
        for (int i = 0; i < BIGINT_WORDS; i++) {
            uint64_t prod = (uint64_t)a->data[i] * lo + carry;
            result->data[i] = (uint32_t)prod;
            carry = prod >> 32;
        }
    } else {
        // 64-bit scalar: need two multiplications and add
        BigInt temp1, temp2;
        
        // temp1 = a * lo
        uint64_t carry = 0;
        for (int i = 0; i < BIGINT_WORDS; i++) {
            uint64_t prod = (uint64_t)a->data[i] * lo + carry;
            temp1.data[i] = (uint32_t)prod;
            carry = prod >> 32;
        }
        
        // temp2 = a * hi, shifted left by 32 bits
        init_bigint(&temp2, 0);
        carry = 0;
        for (int i = 0; i < BIGINT_WORDS - 1; i++) {
            uint64_t prod = (uint64_t)a->data[i] * hi + carry;
            temp2.data[i + 1] = (uint32_t)prod;
            carry = prod >> 32;
        }
        
        // result = temp1 + temp2
        ptx_u256Add(result, &temp1, &temp2);
    }
}
// ============================================================
// SIMPLE FIX: Don't re-compute hash - just use the known target!
// 
// BSGS guarantees: if we found a match, then priv_found * G = Q
// So the hash160 of priv_found's public key IS the target hash.
// No need to recompute it!
// ============================================================

// Add this device variable to store target hash as hex string
__device__ char g_target_hash160_hex[41] = {0};

__global__ void random_bsgs_256_hybrid_v3(
    const BabyEntry* baby_table,
    uint32_t baby_size,
    uint64_t seed,
    uint32_t local_steps
) {
    if (g_found) return;
    
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    
    curandStatePhilox4_32_10_t state;
    curand_init(seed, tid, 0, &state);
    
    BigInt starting_giant_idx;
    generate_random_in_range_256(&starting_giant_idx, &state, &d_total_giants);
    
    BigInt baby_size_bigint;
    init_bigint(&baby_size_bigint, baby_size);
    
    BigInt base_offset;
    bigint_mul_bigint(&base_offset, &starting_giant_idx, &baby_size_bigint);
    
    ECPointJac offset_G;
    scalar_multiply_multi_base_jac(&offset_G, &base_offset);
    bsgs_negate_point_jac(&offset_G, &offset_G);
    
    ECPointJac current;
    add_point_jac(&current, &g_Q_minus_min, &offset_G);
    
    for (uint32_t step = 0; step < local_steps; step++) {
        if (g_found) return;
        
        uint32_t y_parity;
        uint64_t hash = bsgs_jacobian_x_hash(&current, &y_parity);
        
        int32_t match_idx = bsgs_search_with_parity(baby_table, baby_size, 
                                                      hash, y_parity);
        
        if (match_idx >= 0) {
            uint32_t baby_idx = baby_table[match_idx].index;
            
            // ============================================
            // FIX: VERIFY THE MATCH BEFORE ACCEPTING
            // ============================================
            
            // Compute candidate private key
            BigInt total_giant_idx;
            copy_bigint(&total_giant_idx, &starting_giant_idx);
            BigInt step_bigint;
            init_bigint(&step_bigint, step);
            ptx_u256Add(&total_giant_idx, &total_giant_idx, &step_bigint);
            
            BigInt giant_offset;
            bigint_mul_bigint(&giant_offset, &total_giant_idx, &baby_size_bigint);
            
            BigInt priv_candidate;
            copy_bigint(&priv_candidate, &d_min_bigint);
            ptx_u256Add(&priv_candidate, &priv_candidate, &giant_offset);
            
            BigInt baby_idx_bigint;
            init_bigint(&baby_idx_bigint, baby_idx);
            ptx_u256Add(&priv_candidate, &priv_candidate, &baby_idx_bigint);
            
            // ============================================
            // VERIFICATION: Compute priv_candidate * G and compare to target Q
            // ============================================
            ECPointJac verification_point;
            scalar_multiply_multi_base_jac(&verification_point, &priv_candidate);
            
            // Convert both to affine and compare X coordinates fully
            ECPoint verify_affine, target_affine;
            jacobian_to_affine(&verify_affine, &verification_point);
            jacobian_to_affine(&target_affine, &g_target_Q);
            
            // Full 256-bit comparison of X coordinates
            bool x_match = true;
            for (int i = 0; i < BIGINT_WORDS; i++) {
                if (verify_affine.x.data[i] != target_affine.x.data[i]) {
                    x_match = false;
                    break;
                }
            }
            
            // Also verify Y coordinates match (not just parity)
            bool y_match = true;
            for (int i = 0; i < BIGINT_WORDS; i++) {
                if (verify_affine.y.data[i] != target_affine.y.data[i]) {
                    y_match = false;
                    break;
                }
            }
            
            if (!x_match || !y_match) {
                // FALSE POSITIVE - hash collision, skip this match
                continue;  // Keep searching
            }
            
            // ============================================
            // VERIFIED MATCH - this is the real key!
            // ============================================
            if (atomicCAS((int*)&g_found, 0, 1) == 0) {
                bigint_to_hex(&priv_candidate, g_found_hex);
                
                for (int k = 0; k < 41; k++) {
                    g_found_hash160[k] = g_target_hash160_hex[k];
                }
            }
            return;
        }
        
        add_point_jac(&current, &current, &g_neg_mG);
    }
}
// In run_bsgs_random_with_pubkey, add this BEFORE the search loop:
// Copy target hash hex string to device
// cudaMemcpyToSymbol(g_target_hash160_hex, hash160_hex, 41);

// ============================================================
// UPDATED run function with the fix
// ============================================================
bool run_bsgs_random_with_pubkey(
    const char* min_hex,
    const char* max_hex,
    const char* hash160_hex,
    const char* pubkey_hex,
    int blocks,
    int threads,
    int device_id
) {
    printf("=== RANDOM BSGS Mode (256-bit FIXED) ===\n");
    printf("Public Key: %s\n", pubkey_hex);
    
    BigInt min_bigint, max_bigint;
    hex_to_bigint(min_hex, &min_bigint);
    hex_to_bigint(max_hex, &max_bigint);
    
    uint8_t target_hash[20];
    hex_string_to_bytes(hash160_hex, target_hash, 20);
    
    ECPoint target_Q_affine;
    parse_pubkey_hex(pubkey_hex, &target_Q_affine);
    
    ECPointJac target_Q_jac;
    copy_bigint(&target_Q_jac.X, &target_Q_affine.x);
    copy_bigint(&target_Q_jac.Y, &target_Q_affine.y);
    init_bigint(&target_Q_jac.Z, 1);
    target_Q_jac.infinity = false;
    
    cudaMemcpyToSymbol(d_min_bigint, &min_bigint, sizeof(BigInt));
    cudaMemcpyToSymbol(d_max_bigint, &max_bigint, sizeof(BigInt));
    cudaMemcpyToSymbol(d_target, target_hash, 20);
    cudaMemcpyToSymbol(g_target_Q, &target_Q_jac, sizeof(ECPointJac));
    
    // NEW: Copy target hash160 as hex string for display
    cudaMemcpyToSymbol(g_target_hash160_hex, hash160_hex, 41);
    
    BigInt range;
    cpu_u256Sub(&range, &max_bigint, &min_bigint);
    
    print_bigint_approx("Range", &range);
    int range_bits = host_bigint_bit_length(&range);
    printf("Range bit length: %d bits\n", range_bits);
    
    uint32_t table_size;
    int baby_bits;
    
    if (range_bits <= 40) baby_bits = 20;
    else if (range_bits <= 48) baby_bits = 24;
    else if (range_bits <= 60) baby_bits = 28;
    else baby_bits = 28;
    
    table_size = (1U << baby_bits);
    size_t table_bytes = table_size * sizeof(BabyEntry);
    printf("Baby step size: 2^%d = %u entries (%.2f MB)\n", 
           baby_bits, table_size, table_bytes / (1024.0 * 1024.0));
    
    BabyEntry* d_baby_table;
    cudaError_t err = cudaMalloc(&d_baby_table, table_bytes);
    if (err != cudaSuccess) {
        printf("ERROR: Failed to allocate baby table: %s\n", cudaGetErrorString(err));
        return false;
    }
    cudaMemcpyToSymbol(g_baby_table, &d_baby_table, sizeof(BabyEntry*));
    
    printf("Building baby table...\n");
    auto build_start = std::chrono::high_resolution_clock::now();
    
    bsgs_build_table_kernel<<<256, 256>>>(d_baby_table, table_size);
    cudaDeviceSynchronize();
    
    printf("Sorting baby table...\n");
    thrust::device_ptr<BabyEntry> d_ptr(d_baby_table);
    thrust::sort(d_ptr, d_ptr + table_size,
        [] __device__ (const BabyEntry& a, const BabyEntry& b) {
            return a.x_hash < b.x_hash;
        });
    cudaDeviceSynchronize();
    
    auto build_end = std::chrono::high_resolution_clock::now();
    double build_time = std::chrono::duration<double>(build_end - build_start).count();
    printf("Baby table ready in %.2f seconds\n", build_time);
    
    printf("Precomputing adjusted target...\n");
    bsgs_precompute_kernel<<<1, 1>>>(table_size);
    cudaDeviceSynchronize();
    
    BigInt total_giants, remainder;
    host_bigint_div_scalar(&total_giants, &remainder, &range, table_size);
    if (!host_bigint_is_zero(&remainder)) {
        BigInt one; init_bigint(&one, 1);
        host_bigint_add(&total_giants, &total_giants, &one);
    }
    
    cudaMemcpyToSymbol(d_total_giants, &total_giants, sizeof(BigInt));
    
    print_bigint_approx("Total giant steps", &total_giants);
    
    uint32_t local_steps = 1000;
    uint64_t threads_per_launch = (uint64_t)threads * blocks;
    
    printf("\nConfiguration (RANDOM mode):\n");
    printf("  Threads per launch: %llu\n", threads_per_launch);
    printf("  Local steps per thread: %u\n", local_steps);
    printf("  Checks per launch: %llu\n", threads_per_launch * local_steps);
    printf("\nStarting RANDOM BSGS search...\n");
    
    std::random_device rd;
    uint64_t base_seed = ((uint64_t)rd() << 32) | rd();
    
    auto search_start = std::chrono::high_resolution_clock::now();
    uint64_t launch_count = 0;
    uint64_t total_checks = 0;
    
    while (true) {
        uint64_t seed = base_seed + launch_count * 0x9E3779B97F4A7C15ULL;
        
        // Use the v3 kernel with simple hash fix
        random_bsgs_256_hybrid_v3<<<blocks, threads>>>(
            d_baby_table,
            table_size,
            seed,
            local_steps
        );
        
        cudaDeviceSynchronize();
        
        int found_flag;
        cudaMemcpyFromSymbol(&found_flag, g_found, sizeof(int));
        
        if (found_flag) {
            char found_hex[65], found_hash160[41];
            cudaMemcpyFromSymbol(found_hex, g_found_hex, 65);
            cudaMemcpyFromSymbol(found_hash160, g_found_hash160, 41);
            
            auto search_end = std::chrono::high_resolution_clock::now();
            double search_time = std::chrono::duration<double>(search_end - search_start).count();
            
            printf("\n\n=== KEY FOUND ===\n");
            printf("Private Key: %s\n", found_hex);
            printf("Hash160: %s\n", found_hash160);
            printf("Search time: %.2f seconds\n", search_time);
            printf("Total checks: %llu\n", total_checks);
            printf("Launches: %llu\n", launch_count);
            
            cudaFree(d_baby_table);
            return true;
        }
        
        launch_count++;
        total_checks += threads_per_launch * local_steps;
        
        if (launch_count % 10 == 0) {
            auto now = std::chrono::high_resolution_clock::now();
            double elapsed = std::chrono::duration<double>(now - search_start).count();
            double rate = total_checks / elapsed;
            
            printf("\rLaunches: %llu | Checks: %.2e | Rate: %.2f M/s | Time: %.1fs",
                   launch_count, (double)total_checks, rate / 1e6, elapsed);
            fflush(stdout);
        }
    }
    
    cudaFree(d_baby_table);
    return false;
}
// Updated main
int main(int argc, char* argv[]) {
    if (argc < 5) {
        std::cerr << "Usage: " << argv[0] << " <min> <max> <hash160> <pubkey>" << std::endl;
        return 1;
    }
    
    cudaSetDevice(0);
    init_gpu_constants();
    
    return run_bsgs_random_with_pubkey(argv[1], argv[2], argv[3], argv[4], 256, 256, 0) ? 0 : 1;
}