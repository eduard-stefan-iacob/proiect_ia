#ifndef MAP_H
#define MAP_H

typedef struct {
    int rows;
    int cols;
    double *data;
} TopoMap;

int map_load(TopoMap *map, const char *path);
void map_free(TopoMap *map);
double map_sample(const TopoMap *map, double x, double y, double area_x, double area_y);
int map_is_obstacle(const TopoMap *map, double x, double y, double area_x, double area_y);

#endif
