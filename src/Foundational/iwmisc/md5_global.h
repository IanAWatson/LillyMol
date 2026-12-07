/* GLOBAL.H - RSAREF types and constants
 */

#ifndef FOUNDATIONAL_IWMISC_MD5_GLOBAL_H_
#define FOUNDATIONAL_IWMISC_MD5_GLOBAL_H_

#include <stdint.h>

/* PROTOTYPES should be set to one if and only if the compiler supports
  function argument prototyping.
  The following makes PROTOTYPES default to 0 if it has not already
  been defined with C compiler flags.
 */

#ifndef PROTOTYPES
#define PROTOTYPES 1
#endif

/* POINTER defines a generic pointer type */
typedef unsigned char *POINTER;

/* UINT2 defines a two byte word */
typedef uint16_t UINT2;

/* MD5 arithmetic must wrap at 32 bits, including on LP64 platforms. */
typedef uint32_t UINT4;

/* PROTO_LIST is defined depending on how PROTOTYPES is defined above.
If using PROTOTYPES, then PROTO_LIST returns the list, otherwise it
  returns an empty list.
 */
#if PROTOTYPES
#define PROTO_LIST(list) list
#else
#define PROTO_LIST(list) ()
#endif


#endif /* FOUNDATIONAL_IWMISC_MD5_GLOBAL_H_ */
