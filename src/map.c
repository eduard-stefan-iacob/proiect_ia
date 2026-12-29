#include "map.h"
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>

static void skip_ws(FILE *fp)
{
    int ch;
    while((ch = fgetc(fp)) != EOF) {
        if(isspace(ch)) continue;
        if(ch == '#') {
            while((ch = fgetc(fp)) != EOF && ch != '\n');
            continue;
        }
        ungetc(ch, fp);
        return;
    }
}

int map_load(TopoMap *map, const char *path) {
    FILE *fp = fopen(path, "r");
    if(!fp) {
        fprintf(stderr, "eroare nu se poate deschide harta '%s'\n", path);
        return -1;
    }

    int rows=0, cols=0;
    skip_ws(fp);
    if(fscanf(fp, "%d", &rows) != 1 || rows <= 0) {
        fprintf(stderr, "eroare numar de linii invalid in harta '%s'\n", path);
        fclose(fp);
        return -1;
    }
    skip_ws(fp);
    if(fscanf(fp, "%d", &cols) != 1 || cols <= 0) {
        fprintf(stderr, "eroare numr de coloane invalid in harta '%s'\n", path);
        fclose(fp);
        return -1;
    }

    size_t total = (size_t)rows * (size_t)cols;
    double *data = (double *)malloc(total * sizeof(double));
    if(!data) {
        fprintf(stderr, "eroare memorie insuficienta pentru harta %dx%d\n", rows, cols);
        fclose(fp);
        return -1;
    }

    for(size_t i=0; i<total; i++) {
        skip_ws(fp);
        int ch = fgetc(fp);
        if(ch == ',') {
            skip_ws(fp);
        } else if(ch != EOF) {
            ungetc(ch, fp);
        }
        if(fscanf(fp, "%lf", &data[i]) != 1) {
            fprintf(stderr, "eroare date incomplete in harta '%s' (%zu/%zu)\n", path, i+1, total);
            free(data);
            fclose(fp);
            return -1;
        }
    }

    fclose(fp);
    map->rows = rows;
    map->cols = cols;
    map->data = data;
    return 0;
}

void map_free(TopoMap *map) {
    if(map != NULL) {
        if(map->data != NULL) {
            free(map->data);
            map->data = NULL;
        }
        map->rows = 0;
        map->cols = 0;
    }
}

double map_sample(const TopoMap *map, double x, double y, double area_x, double area_y) {
    if(!map || !map->data || map->rows <= 0 || map->cols <= 0)
        return 1.0;

    double nx=0.0, ny=0.0;
    if(area_x > 0.0) nx = x / area_x;
    if(area_y > 0.0) ny = y / area_y;

    if(nx < 0.0) nx = 0.0;
    if(nx >= 1.0) nx = 0.999999;
    if(ny < 0.0) ny = 0.0;
    if(ny >= 1.0) ny = 0.999999;

    int col = (int)(nx * map->cols);
    int row = (map->rows - 1) - (int)(ny * map->rows);

    if(col < 0) col = 0;
    if(col >= map->cols) col = map->cols - 1;
    if(row < 0) row = 0;
    if(row >= map->rows) row = map->rows - 1;

    return map->data[row * map->cols + col];
}

int map_is_obstacle(const TopoMap *map, double x, double y, double area_x, double area_y) {
    double val = map_sample(map, x, y, area_x, area_y);
    if(val <= 0.0) {
        return 1;
    } else {
        return 0;
    }
}
