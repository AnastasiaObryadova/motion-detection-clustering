#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include "optical_flow_clustering.h"

void MarkingDirectionMovementKeyPoints(float Vx, float Vy, int idxKP, char* KPmark, int* right, int* left, int* up, int* down){
    
    if (Vx > 0.0001){
        (*right)++;
        if(Vy > 0.0001){
            (*up)++;
            KPmark[idxKP] = 1;

        }
        else if(Vy < -0.0001){
            (*down)++;
            KPmark[idxKP] = 4;
        }
    }
    else if(Vx < -0.0001){
        (*left)++;
        if(Vy > 0.0001){
            (*up)++;
            KPmark[idxKP] = 2;
        }
        else if(Vy < -0.0001){
            (*down)++;
            KPmark[idxKP] = 3;
        }

    }
}

void Optical_Flow_Calculation_BlocksGrd(OpticalFlowCalculationParam* OpticalFlowCalculationParams, int* right, int* left, int* up, int* down){
    int frame_height = OpticalFlowCalculationParams->frame_height;
    int frame_width = OpticalFlowCalculationParams->frame_width;
    int* resize_keypoints1 = OpticalFlowCalculationParams->resize_keypoints1; //{x1, y1, x2, y2...}
    float min_gradient_magnitude = OpticalFlowCalculationParams->min_gradient_magnitude; //==0 - нет фильтрации. если точка не проходит фильтр ее скорость = 0
    char *KPmark = OpticalFlowCalculationParams->KPmark; //содержит марку направления для каждой точки
    char* Vx_data = OpticalFlowCalculationParams->Vx_data;
    char* Vy_data = OpticalFlowCalculationParams->Vy_data;
    int KPnum1 = OpticalFlowCalculationParams->KPnum1; //количество ключевых точек в resize_keypoints1
    int max_data_size  = OpticalFlowCalculationParams->max_data_size;

    char* frame1 = OpticalFlowCalculationParams->frame1; //предыдущий кадр
    char* frame = OpticalFlowCalculationParams->frame;

    int block_size = OpticalFlowCalculationParams->block_size; //размер окна нечетный
    int frame_data_size = frame_height * frame_width;
    //вычисление скорости методом Лукаса-Канаде
    memset(Vx_data, 0, max_data_size * sizeof(char));
    memset(Vy_data, 0, max_data_size * sizeof(char));
    memset(KPmark, 0, max_data_size * sizeof(char));
    
    for(int k = 0; k < KPnum1 * 2; k = k + 2){//проход по ключевым точкам
        
        float sum_Ix2 = 0.0f;
        float sum_Iy2 = 0.0f;
        float sum_IxIy = 0.0f;
        float sum_IxIt = 0.0f;
        float sum_IyIt = 0.0f;
        
        int idx_center = resize_keypoints1[k + 1] * frame_width + resize_keypoints1[k];//индекс текущей ключевой точки
        
        // + 1 пиксель по краям для вычисления градиентов
        int margin = 1;
        int block_extended = block_size + 2 * margin;

        float Ix_block[block_size * block_size];
        float Iy_block[block_size * block_size];
        float It_block[block_size * block_size];
        memset(Ix_block, 0, sizeof(Ix_block));
        memset(Iy_block, 0, sizeof(Iy_block));
        memset(It_block, 0, sizeof(It_block));

        for (int y = 0; y < block_extended; y++) {
            for (int x = 0; x < block_extended; x++) {
                int px = resize_keypoints1[k] - margin + x;
                int py = resize_keypoints1[k + 1] - margin + y;

                if (px < 1 || px >= frame_width - 1 || py < 1 || py >= frame_height - 1)
                    continue;

                int idx_img = py * frame_width + px;

                float dx = (frame1[py * frame_width + (px + 1)] - frame1[py * frame_width + (px - 1)]) / 2.0f;
                float dy = (frame1[(py + 1) * frame_width + px] - frame1[(py - 1) * frame_width + px]) / 2.0f;
                float dt = (frame[idx_img] - frame1[idx_img]);

                int local_x = x - margin;
                int local_y = y - margin;

                if (local_x >= 0 && local_x < block_size && local_y >= 0 && local_y < block_size) {
                    int local_idx = local_y * block_size + local_x;
                    Ix_block[local_idx] = dx;
                    Iy_block[local_idx] = dy;
                    It_block[local_idx] = dt;
                }
            }
        }
           
        for (int j = 0; j < block_size; j++) {
            for (int i = 0; i < block_size; i++) {
                int idx_block = j * block_size + i;

                float ix = Ix_block[idx_block];
                float iy = Iy_block[idx_block];
                float it = It_block[idx_block];

                sum_Ix2 += ix * ix;
                sum_Iy2 += iy * iy;
                sum_IxIy += ix * iy;
                sum_IxIt += ix * it;
                sum_IyIt += iy * it;
            }
        }
        
        // Решение системы 
        float Vx = 0.0f;
        float Vy = 0.0f;
        if(sum_Ix2 + sum_Iy2 < min_gradient_magnitude){
            
            // точка ненадежна
            continue;
        }
        else{
            float denom = sum_Ix2 * sum_Iy2 - sum_IxIy * sum_IxIy;
            
            if(fabs(denom) > 1e-6) {
                Vx = (-sum_Iy2 * sum_IxIt + sum_IxIy * sum_IyIt) / denom;
                Vy = (-sum_Ix2 * sum_IyIt + sum_IxIy * sum_IxIt) / denom;
            }
        }
    
        // максимальная скорость, которая соответствует яркости 255
        float max_speed = 0.5f;
        int Vx_int = 0;
        int Vy_int = 0;
        //фильтр по скорости 
        if(((fabsf(Vx) < fabsf(Vy)) && (fabsf(Vx) < 0.5f)) || ((fabsf(Vx) >= fabsf(Vy)) && (fabsf(Vy) < 0.5f))){
            Vx = 0.0f;
            Vy = 0.0f;
            
        }
        else 
        {
            Vx = 5.0f;
            Vy = 5.0f;

            Vx_int = abs((int)( (Vx / max_speed) * 255)); 
            Vy_int = abs((int)( (Vy / max_speed) * 255));

            if (Vx_int < 0) Vx_int = 0;
            if (Vx_int > 255) Vx_int = 255;

            if (Vy_int < 0) Vy_int = 0;
            if (Vy_int > 255) Vy_int = 255;
        }
        
        Vx_data[idx_center] = Vx_int;
        Vy_data[idx_center] = Vy_int;
        //маркировка направления движения точки
        MarkingDirectionMovementKeyPoints(Vx, Vy, k/2, KPmark, right, left, up, down);
        
    }          
    memcpy(frame1, frame, frame_data_size);//сохранение предыдущего кадра
        
}

 void Optical_Flow_Calculation_FullGrd(OpticalFlowCalculationParam* OpticalFlowCalculationParams, float* Ix, float* Iy, float* It){
     int frame_height = OpticalFlowCalculationParams->frame_height;
     int frame_width = OpticalFlowCalculationParams->frame_width;
     int* resize_keypoints1 = OpticalFlowCalculationParams->resize_keypoints1; //{x1, y1, x2, y2...}
     float min_gradient_magnitude = OpticalFlowCalculationParams->min_gradient_magnitude; //==0 - нет фильтрации. если точка не проходит фильтр ее скорость = 0
     char *KPmark = OpticalFlowCalculationParams->KPmark; //содержит марку направления для каждой точки
     char* Vx_data = OpticalFlowCalculationParams->Vx_data;
     char* Vy_data = OpticalFlowCalculationParams->Vy_data;
     int KPnum1 = OpticalFlowCalculationParams->KPnum1; //количество ключевых точек в resize_keypoints1
     int max_data_size  = OpticalFlowCalculationParams->max_data_size;

     char* frame1 = OpticalFlowCalculationParams->frame1; //предыдущий кадр
     char* frame = OpticalFlowCalculationParams->frame;

     int block_size = OpticalFlowCalculationParams->block_size; //размер окна нечетный
     int frame_data_size = frame_height * frame_width;
    
     //вычисление скорости методом Лукаса-Канаде
     memset(Vx_data, 0, max_data_size);
     memset(Vy_data, 0, max_data_size);
     memset(KPmark, 0, max_data_size);

     for (int y = 1; y < frame_height - 1; y++) {
         for (int x = 1; x < frame_width - 1; x++) {
             // Простые операторы градиента:
             int idx = y * frame_width + x;
             float dx = (frame1[idx + 1] - frame1[idx - 1]) / 2.0f;
             float dy = (frame1[(y + 1)* frame_width  + x] - frame1[(y - 1) * frame_width  + x]) / 2.0f;
             float dt = (frame[idx] - frame1[idx]); 
             Ix[idx] = dx;//вертикальные границы объектов
             Iy[idx] = dy;//горизонтальные границы объектов
             It[idx] = dt;//изменяющиеся области 

         }
     }
     for(int k = 0; k < KPnum1 * 2; k = k + 2){//проход по ключевым точкам 
        
         float sum_Ix2 = 0.0f;
         float sum_Iy2 = 0.0f;
         float sum_IxIy = 0.0f;
         float sum_IxIt = 0.0f;
         float sum_IyIt = 0.0f;
         int idx_center = resize_keypoints1[k + 1] * frame_width + resize_keypoints1[k];//индекс текущей ключевой точки
        
         // Обработка блока 
         for (int j = -block_size/2; j <= block_size/2; j++) {
             for (int i = -block_size/2; i <= block_size/2; i++) {
                 int idx = (resize_keypoints1[k + 1] + j) * frame_width + (resize_keypoints1[k] + i);//текущий пиксель блока
                
                 float ix = Ix[idx];
                 float iy = Iy[idx];
                 float it = It[idx];

                 sum_Ix2 += ix * ix;
                 sum_Iy2 += iy * iy;
                 sum_IxIy += ix * iy;
                 sum_IxIt += ix * it;
                 sum_IyIt += iy * it;
             }
         }
         // Решение системы 
         float Vx = 0.0f;
         float Vy = 0.0f;
         if(sum_Ix2 + sum_Iy2 < min_gradient_magnitude){
            
             // точка ненадежна
             continue;
         }
         else{
             float denom = sum_Ix2 * sum_Iy2 - sum_IxIy * sum_IxIy;
            
             if(fabs(denom) > 1e-6) {
                 Vx = (-sum_Iy2 * sum_IxIt + sum_IxIy * sum_IyIt) / denom;
                 Vy = (-sum_Ix2 * sum_IyIt + sum_IxIy * sum_IxIt) / denom;
             }
         }

         // максимальная скорость, которая соответствует яркости 255
         float max_speed = 1.0f;
         int Vx_int = 0;
         int Vy_int = 0;
         //фильтр по скорости
         if(((fabsf(Vx) < fabsf(Vy)) && (fabsf(Vx) < 0.5)) || ((fabsf(Vx) >= fabsf(Vy)) && (fabsf(Vy) < 0.5))){
             Vx = 0.0f;
             Vy = 0.0f;
         }
         else 
         {
             Vx_int = abs((int)( (Vx / max_speed) * 255)); 
             Vy_int = abs((int)( (Vy / max_speed) * 255));

             if (Vx_int < 0) Vx_int = 0;
             if (Vx_int > 255) Vx_int = 255;

             if (Vy_int < 0) Vy_int = 0;
             if (Vy_int > 255) Vy_int = 255;
         }
        

         Vx_data[idx_center] = Vx_int;
         Vy_data[idx_center] = Vy_int;

         MarkingDirectionMovementKeyPoints(Vx, Vy, k/2, KPmark, right, left, up, down);
        
     }
     memcpy(frame1, frame, frame_data_size);//сохранение предыдущего кадра
 }

void KmeansS(KmeansParam* params, FrameObjectsData* out, float Wb){
    int indexI = params->indexI;
    int k = params->k;
    int* keypoints_mark = params->keypoints_mark;
    int n = params->points_num;
    float* s = params->s;
    int borders = params->borders;
    int minb = params->minb;
    int maxa = params->maxa;
    float eps = params->eps;

    char* cluster_mark = params->cluster_mark;
    memset(cluster_mark, 0, FRAME_WIDTH * FRAME_HEIGHT * sizeof(char));
    int sumX[k];
    int sumY[k];
    int ClusterCenters[k * 2];//координаты центров кластеров
    int ClusterCenters0[k * 2];//предыдущие координаты центров кластеров
    int nKP[k];//счетчик количества точек в кластере
    memset(ClusterCenters, 0, k * 2 * sizeof(int));
    memset(ClusterCenters0, 0, k * 2 * sizeof(int));
   
    // km++
    int rand_num = (rand() % n) * 2; 
    ClusterCenters[1] = keypoints_mark[indexI + rand_num + 1];
    ClusterCenters[0] = keypoints_mark[indexI + rand_num];
    int d_arr[k * n];//квадрат расстояния от каждой точки до центра кластера 1 - k
    
    memset(d_arr, 0, sizeof(int) * k * n);
    for(int ik = 1; ik < k; ik++){//кластер, центр которого ищем
        int maxd = 0;
        for(int j = 0; j < n; j++){//проход по ключевым точкам
            int mind = 100000000;
            for(int ik2 = 0; ik2 < ik; ik2++){//кластеры, центры которых уже нашли
                int dis = ((ClusterCenters[2 * ik2 ] - keypoints_mark[indexI + j * 2]) * (ClusterCenters[2 * ik2 ] - 
                keypoints_mark[indexI + j * 2]) + ((ClusterCenters[2 * ik2  + 1] - 
                keypoints_mark[indexI + j * 2 + 1]) * (ClusterCenters[2 * ik2  + 1] - keypoints_mark[indexI + j * 2 + 1])));
                if(mind > dis){//минимальное расстояние до точки от найденных центров
                    mind = dis;
                }
            }
            if(maxd < mind) {//точка минимальное расстояние от которой до центров максимально
                maxd = mind;
                ClusterCenters[2 * ik + 1] = keypoints_mark[indexI + j * 2 + 1];
                ClusterCenters[2 * ik] = keypoints_mark[indexI + j * 2];

            }
        }
    }

    memset(sumX, 0, sizeof(sumX));
    memset(sumY, 0, sizeof(sumY));
    memset(nKP, 0, sizeof(nKP));
    int maxClusterCenterMove = 1000;
    while(maxClusterCenterMove > eps){
        for(int ik = 0; ik < k; ik++){
            ClusterCenters0[ik * 2 + 1] = ClusterCenters[ik * 2 + 1];
            ClusterCenters0[ik * 2] = ClusterCenters[ik * 2];
        }
        memset(sumX, 0, sizeof(sumX));
        memset(sumY, 0, sizeof(sumY));
        memset(nKP, 0, sizeof(nKP));
        for(int j = 0; j < n; j++){//проход по ключевым точкам
            int minD = 1000000;//минимальное расстояние от ключевой точки до центра кластера
            int bestCluster = -1;
            for(int ik = 0; ik < k; ik++){//проход по кластерам
                int d = ((ClusterCenters[2 * ik] - keypoints_mark[indexI + j * 2]) * (ClusterCenters[2 * ik] - 
                keypoints_mark[indexI + j * 2]) + ((ClusterCenters[2 * ik + 1] - 
                keypoints_mark[indexI + j * 2 + 1]) * (ClusterCenters[2 * ik + 1] - keypoints_mark[indexI + j * 2 + 1])));
                
                if(minD > d){
                    minD = d;
                    bestCluster = ik;
                }
            }
            if(bestCluster == -1) printf("ERR bestCluster == -1");//на первом кадре тк. KPnum1 =0 для предыдущего кадра
            else{
                cluster_mark[j] = bestCluster + 1;//нумерует все точки кластерами 1, 2, 3, 4 ... k
                sumX[bestCluster] += keypoints_mark[indexI + j * 2];//сумма координат по х всех точек кластера 
                sumY[bestCluster] += keypoints_mark[indexI + j * 2 + 1];
                nKP[bestCluster]++;
            }
        }
        
        for(int ik = 0 ; ik < k; ik++){//проход по кластерам для изменения центра 
            ClusterCenters[2 * ik] = (sumX[ik]/nKP[ik]);
            ClusterCenters[2 * ik + 1] = (sumY[ik]/nKP[ik]);
            
        }
        //условие выхода

        maxClusterCenterMove = (maxClusterCenterMove < ((ClusterCenters[0]-ClusterCenters0[0]) * (ClusterCenters[0]-ClusterCenters0[0]) +
        (ClusterCenters[0 + 1]-ClusterCenters0[0 + 1]) * (ClusterCenters[0 + 1]-ClusterCenters0[0 + 1])));

        for(int ik = 1; ik < k; ik++){
            if ((maxClusterCenterMove < ((ClusterCenters[ik]-ClusterCenters0[ik]) * (ClusterCenters[ik]-ClusterCenters0[ik]) +
            (ClusterCenters[ik + 1]-ClusterCenters0[ik + 1]) * (ClusterCenters[ik + 1]-ClusterCenters0[ik + 1]))) || (maxClusterCenterMove == -1)){
                maxClusterCenterMove = ((ClusterCenters[ik]-ClusterCenters0[ik]) * (ClusterCenters[ik]-ClusterCenters0[ik]) +
                (ClusterCenters[ik + 1]-ClusterCenters0[ik + 1]) * (ClusterCenters[ik + 1]-ClusterCenters0[ik + 1]));
            }
        }
        
    }
    int count[k];
    memset(count, 0, sizeof(int) * k);

    int cluster_points[2 * n * k];//координаты точек отсортированные по кластерам    
    memset(cluster_points, 0, sizeof(int) * k * 2 * n);
    for(int ik = 0 ; ik < k; ik++){//проход по кластерам
        for(int j = 0; j < n; j++){//проход по ключевым точкам
        
            
            if(cluster_mark[j]-1 == ik){
                cluster_points[(count[ik] + ik * n) * 2 ] = keypoints_mark[indexI + j * 2];//x
                cluster_points[(count[ik] + ik * n) * 2 + 1] = keypoints_mark[indexI + j * 2 + 1];//y
                count[ik]++;
            }
        }
    }

    if(borders == 1){//отображение границ
        int LT_ClusterCorners[k * 2];//левые верхние углы всех кластеров
        int RB_ClusterCorners[k * 2];
        memset(LT_ClusterCorners, 0, k * 2 * sizeof(int));
        memset(RB_ClusterCorners, 0, k * 2 * sizeof(int));
        for(int l = 0; l < k * 2; l++) {
            RB_ClusterCorners[l] = 0;  
            LT_ClusterCorners[l] = 640;  
        }
        //рамки
        for(int ik = 0; ik < k; ik++){
            for(int j = 0; j < nKP[ik]; j++){//проход по ключевым точкам
                
                if (cluster_points[(j + ik * n) * 2] < LT_ClusterCorners[ik * 2])
                LT_ClusterCorners[ik * 2] = cluster_points[(j + ik * n) * 2];//x
                if (cluster_points[(j + ik * n) * 2 + 1]  < LT_ClusterCorners[ik * 2 + 1]) 
                LT_ClusterCorners[ik * 2 + 1] = cluster_points[(j + ik * n) * 2 + 1];//y
                if (cluster_points[(j + ik * n) * 2]  > RB_ClusterCorners[ik * 2]) 
                RB_ClusterCorners[ik * 2] = cluster_points[(j + ik * n) * 2] ;//x
                if (cluster_points[(j + ik * n) * 2 + 1] > RB_ClusterCorners[ik * 2 + 1]) 
                RB_ClusterCorners[ik * 2 + 1] = cluster_points[(j + ik * n) * 2 + 1] ;//y
            }
            
        }
        for(int ik = 0; ik < k; ik++){//проход по кластерам
            if((LT_ClusterCorners[2 * ik] == 640) ){
            }
            else{
                out->border[out->border_count].w = abs(LT_ClusterCorners[2 * ik] - RB_ClusterCorners[2 * ik]);
                out->border[out->border_count].h = abs(LT_ClusterCorners[2 * ik + 1] - RB_ClusterCorners[2 * ik + 1]);
                out->border[out->border_count].x = LT_ClusterCorners[2 * ik];
                out->border[out->border_count].y = LT_ClusterCorners[2 * ik + 1];
                out->border[out->border_count].color=0xff00ff00;
                out->border_count++;

            }
        }
    }
    else{
        //коэффициент силуэта
        float distance[n * k];//среднее расстояние до точек в том же кластере (a)
        memset(distance, 0, sizeof(float) * k * n);
        
        for(int ik = 0 ; ik < k; ik++){//расстояние до точек в том же кластере
            
            for(int j = 0; j < nKP[ik]; j++){
                for(int j2 = 0; j2 < nKP[ik]; j2++){
                    distance[n * ik + j] = distance[n * ik + j] + sqrt((cluster_points[(j2 + ik * n) * 2] - cluster_points[(j + ik * n) * 2]) * (cluster_points[(j2 + ik * n) * 2] - cluster_points[(j + ik * n) * 2]) +
                    (cluster_points[(j2 + ik * n) * 2 + 1] - cluster_points[(j + ik * n) * 2 + 1]) * (cluster_points[(j2 + ik * n) * 2 + 1] - cluster_points[(j + ik * n) * 2 + 1]));
                    
                }
            }
        }
        for(int ik = 0 ; ik < k; ik++){//среднее расстояние до точек в том же кластере
            for(int j = 0; j < nKP[ik]; j++){
                    
                distance[n * ik + j] = (distance[n * ik + j]/nKP[ik]);
            }
        }
        
        float distance2[k * n * k];//среднее расстояние до точек других кластеров для каждой точки (b)
        memset(distance2, 0, sizeof(float) * k * n * k);
        for (int i = 0; i < k * n * k; i++) distance2[i] = 100000.0f;
        for(int ik = 0 ; ik < k; ik++){//расстояние до точек других кластеров
            for(int j = 0; j < nKP[ik]; j++){
                for(int ik2 = 0; ik2 < ik; ik2++){

                    distance2[ik * n * k + j * k + ik2] = 0;
                    for(int j2 = 0; j2 < nKP[ik2]; j2++){
                        
                        distance2[ik * n * k + j * k + ik2] = distance2[ik * n * k + j * k + ik2] + sqrt((cluster_points[(j2 + ik2 * n) * 2] - cluster_points[(j + ik * n) * 2]) * (cluster_points[(j2 + ik2 * n) * 2] - cluster_points[(j + ik * n) * 2]) +
                        (cluster_points[(j2 + ik2 * n) * 2 + 1] - cluster_points[(j + ik * n) * 2 + 1]) * (cluster_points[(j2 + ik2 * n) * 2 + 1] - cluster_points[(j + ik * n) * 2 + 1]));
                        
                    }
                }
                for(int ik2 = ik + 1; ik2 < k; ik2++){
                    distance2[ik * n * k + j * k + ik2] = 0;
                    for(int j2 = 0; j2 < nKP[ik2]; j2++){
                        distance2[ik * n * k + j * k + ik2] = distance2[ik * n * k + j * k + ik2] + sqrt((cluster_points[(j2 + ik2 * n) * 2] - cluster_points[(j + ik * n) * 2]) * (cluster_points[(j2 + ik2 * n) * 2] - cluster_points[(j + ik * n) * 2]) +
                        (cluster_points[(j2 + ik2 * n) * 2 + 1] - cluster_points[(j + ik * n) * 2 + 1]) * (cluster_points[(j2 + ik2 * n) * 2 + 1] - cluster_points[(j + ik * n) * 2 + 1]));
                        
                    }
                    
                }
            }
        }
        for(int ik = 0 ; ik < k; ik++){//среднее расстояние до точек других кластеров
            for(int j = 0; j < nKP[ik]; j++){
                for(int ik2 = 0; ik2 < k; ik2++){
                
                    distance2[ik * n * k + j * k + ik2] = (distance2[ik * n * k + j * k + ik2]/nKP[ik2]);
                }
            }
        }
        for(int ik = 0 ; ik < k; ik++){//минимальное среднее расстояние до точек других кластеров
            for(int j = 0; j < nKP[ik]; j++){
                for(int ik2 = 1; ik2 < k; ik2++){
                    if(distance2[ik * n * k + j * k + 0] > distance2[ik * n * k + j * k + ik2]){
                        distance2[ik * n * k + j * k + 0] = distance2[ik * n * k + j * k + ik2];
                    }
                }
            }
        }
        for(int ik = 0 ; ik < k; ik++){//итоговый коэффициент силуэта
            for(int j = 0 ; j < nKP[ik]; j++){
                if(distance[n * ik + j] > maxa || distance2[ik * n * k + j * k + 0] < minb){
                    s[k] = -2.0f;
                    return;
                }
                if(distance[n * ik + j]> distance2[ik * n * k + j * k + 0]*Wb){
                    s[k] = s[k] + (distance2[ik * n * k + j * k + 0]*Wb - distance[n * ik + j])/distance[n * ik + j];
                }
                else{
                    s[k] = s[k] + (distance2[ik * n * k + j * k + 0]*Wb - distance[n * ik + j])/(distance2[ik * n * k + j * k + 0]*Wb);
                }
            }
        }
        s[k] = s[k]/n;
    }
}

void Silhouette(SilhouetteParam* silhouette_param){//определение количества кластеров
    int maxI = silhouette_param->maxI;
    int KPnum = silhouette_param->points_num;
    int* keypoints = silhouette_param->keypoints;
    FrameObjectsData* out = silhouette_param->out;
    char* KPmark = silhouette_param->KPmark;
    int maxK = silhouette_param->maxK;
    int minK = silhouette_param->minK;
    float silhouette_coeff_one_cluster = silhouette_param->silhouette_coeff_one_cluster;

    KmeansParam kmeans_param;
    kmeans_param.borders = 0;
    kmeans_param.eps = silhouette_param->eps;
    kmeans_param.maxa = silhouette_param->maxa;
    kmeans_param.minb = silhouette_param->minb;
    kmeans_param.cluster_mark = silhouette_param->cluster_mark;

    //разделение точек по направлениям
    int keypoints_mark1[KPnum * 2 * maxI];
    memset(keypoints_mark1, 0, sizeof(int) * 2 * KPnum * maxI);
    int index[maxI];
    memset(index, 0, maxI * sizeof(int));
    for(int j = 0; j < KPnum; j++){//подсчет количества точек по направлениям
        for(int i = 1; i <= maxI; i ++){

            if(KPmark[j] == i) {
                index[i-1]++;
            }
        }
    }
    int ind = 0;
    int ptr = 0;
    for(int i = 1; i <= maxI; i ++){
        ind = 0;
        for(int j = 0; j < KPnum; j++){
        
            if(KPmark[j] == i) {
                keypoints_mark1[ptr + ind * 2] = keypoints[j * 2];
                keypoints_mark1[ptr + ind * 2 + 1] = keypoints[j * 2 + 1];
                ind++;
            }
        }
        ptr+= index[i-1] * 2;
        
    }
    
    int cluster_num[4];
    memset(cluster_num, 1, sizeof(int) * 4);
    int indexI = 0;
    for(int i = 0; i < 4; i++){//по направлениям
        
        if(index[i] == 0) cluster_num[i] = 0;//нет ключевых точек для этого направления
        else{
            float s[maxK + 1];//коэффициент силуэта для точек
            kmeans_param.s = s;
            memset(s, 0, sizeof(s));
            for (int l = 0; l <= maxK; l++){
                s[l] = 0;
            } 
            for(int k = minK; k <= maxK; k++){//разное количество кластеров
                if(k == 1){
                    s[k] = silhouette_coeff_one_cluster;
                }
                else{
                    kmeans_param.k = k;
                    kmeans_param.keypoints_mark = keypoints_mark1;
                    kmeans_param.points_num = index[i];
                    if(kmeans_param.points_num < kmeans_param.k) {
                        s[k] = -3;
                        continue;
                    }
                    kmeans_param.indexI = indexI;
                    KmeansS(&kmeans_param, out, 1);
                }
                
                

            }
            float best_k[2] = {-1.0f, 0.0f};//коэффициент силуэта, число кластеров
            for(int k = minK; k <= maxK; k++){
                if(s[k] > best_k[0]){
                    best_k[0] = s[k];
                    best_k[1] = k;
                } 
            }
            kmeans_param.k = best_k[1];
        }
        indexI+= index[i] * 2;
    }
    indexI = 0;
    kmeans_param.borders = 1;
    for(int i = 0; i < 4; i++){
        kmeans_param.points_num = index[i];
        kmeans_param.indexI = indexI;
        if((kmeans_param.k != 0) && (kmeans_param.points_num > kmeans_param.k)) KmeansS(&kmeans_param, out, 1);
        indexI+= index[i] * 2;
    }
}