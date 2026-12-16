/* Exact scan of an HDF5 deflate-only CSR count matrix. h5py supplies the
 * chunk locations and types, and owns neither the buffers nor the POSIX fd. */
#define _FILE_OFFSET_BITS 64
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <stdint.h>
#include <stdlib.h>
#include <unistd.h>
#include <libdeflate.h>

static int read_all(int fd, unsigned char *dst, size_t length, int64_t offset) {
    while (length) {
        ssize_t n = pread(fd, dst, length, offset);
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) return -1;
        dst += n;
        length -= (size_t)n;
        offset += n;
    }
    return 0;
}

/* Read consecutive physical chunks together. An HDF5 metadata block can
 * separate adjacent compressed chunks. Fragmented files are also supported. */
int inflate_chunks(int fd, const int64_t *loc, size_t count, size_t width,
                   size_t required, unsigned char *out) {
    struct libdeflate_decompressor *decoder = libdeflate_alloc_decompressor();
    unsigned char *compressed = NULL;
    size_t capacity = 0;
    int status = -1;
    if (!decoder) return -1;
    for (size_t first = 0; first < count;) {
        int64_t start = loc[2*first];
        int64_t end = start + loc[2*first+1];
        size_t next = first+1;
        while (next < count) {
            int64_t offset = loc[2*next], size = loc[2*next+1];
            if (offset < end || offset-end > 65536 || offset-start+size > 16*1024*1024)
                break;
            end = offset+size;
            next++;
        }
        size_t amount = (size_t)(end-start);
        if (amount > capacity) {
            unsigned char *buffer = realloc(compressed, amount);
            if (!buffer) goto done;
            compressed = buffer;
            capacity = amount;
        }
        if (read_all(fd, compressed, amount, start)) goto done;
        for (size_t j = first; j < next; j++) {
            size_t actual = 0;
            if (libdeflate_zlib_decompress(decoder, compressed+(loc[2*j]-start),
                    (size_t)loc[2*j+1], out+j*width, width, &actual) != LIBDEFLATE_SUCCESS ||
                    actual < (required-j*width < width ? required-j*width : width))
                goto done;
        }
        first = next;
    }
    status = 0;
done:
    free(compressed);
    libdeflate_free_decompressor(decoder);
    return status;
}

/* The row bounds are relative to the start of the supplied data arrays. */
#define DEFINE_SCAN(BITS) \
int64_t select_i##BITS(const int64_t *ptr, size_t rows, const int##BITS##_t *indices, \
        const float *values, const int32_t *lookup, int64_t genes, double *totals, \
        int32_t *out_ptr, int32_t *out_col, float *out_val) { \
    int32_t written = 0; \
    out_ptr[0] = 0; \
    for (size_t row = 0; row < rows; row++) { \
        double sum = 0; \
        for (int64_t i = ptr[row]; i < ptr[row+1]; i++) { \
            int64_t gene = indices[i]; \
            if ((uint64_t)gene >= (uint64_t)genes) return -1; \
            float value = values[i]; \
            sum += value; \
            int32_t selected = lookup[gene]; \
            if (selected >= 0 && value != 0) { \
                out_col[written] = selected; \
                out_val[written++] = value; \
            } \
        } \
        if (totals) totals[row] = sum; \
        out_ptr[row+1] = written; \
    } \
    return written; \
}
DEFINE_SCAN(32)
DEFINE_SCAN(64)
