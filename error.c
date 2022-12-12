/*
 * error.c -- Error message handling for cluster
 *
 */

#include "error.h"

#define Nmsg 200		/* error msg can be fairly long */
char    ERR_MSG[Nmsg];
int     ERR_FLAG;

