//
//  Copyright (c) 2018-2025, Carnegie Mellon University
//  All rights reserved.
//
//  See LICENSE file for information.
//

#include <stdlib.h>
#include <string.h>

static char fftx_iprdftbat_MetaData[] =
    "!!START_METADATA!!\
{\
  \"TransformTypes\": [ \"PRDFTBAT\" ],\
  \"Transforms\": [ \
    {  \"Dimensions\": [ 16 ],\
       \"BatchSize\": 72,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_16_bat_72_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_16_bat_72_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_16_bat_72_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 16 ],\
       \"BatchSize\": 96,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_16_bat_96_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_16_bat_96_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_16_bat_96_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 16 ],\
       \"BatchSize\": 120,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_16_bat_120_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_16_bat_120_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_16_bat_120_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 16 ],\
       \"BatchSize\": 144,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_16_bat_144_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_16_bat_144_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_16_bat_144_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 16 ],\
       \"BatchSize\": 168,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_16_bat_168_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_16_bat_168_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_16_bat_168_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 16 ],\
       \"BatchSize\": 192,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_16_bat_192_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_16_bat_192_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_16_bat_192_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 16 ],\
       \"BatchSize\": 216,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_16_bat_216_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_16_bat_216_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_16_bat_216_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 20 ],\
       \"BatchSize\": 72,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_20_bat_72_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_20_bat_72_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_20_bat_72_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 20 ],\
       \"BatchSize\": 96,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_20_bat_96_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_20_bat_96_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_20_bat_96_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 20 ],\
       \"BatchSize\": 120,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_20_bat_120_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_20_bat_120_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_20_bat_120_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 20 ],\
       \"BatchSize\": 144,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_20_bat_144_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_20_bat_144_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_20_bat_144_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 20 ],\
       \"BatchSize\": 168,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_20_bat_168_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_20_bat_168_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_20_bat_168_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 20 ],\
       \"BatchSize\": 192,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_20_bat_192_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_20_bat_192_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_20_bat_192_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 20 ],\
       \"BatchSize\": 216,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_20_bat_216_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_20_bat_216_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_20_bat_216_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 24 ],\
       \"BatchSize\": 72,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_24_bat_72_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_24_bat_72_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_24_bat_72_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 24 ],\
       \"BatchSize\": 96,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_24_bat_96_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_24_bat_96_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_24_bat_96_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 24 ],\
       \"BatchSize\": 120,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_24_bat_120_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_24_bat_120_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_24_bat_120_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 24 ],\
       \"BatchSize\": 144,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_24_bat_144_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_24_bat_144_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_24_bat_144_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 24 ],\
       \"BatchSize\": 168,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_24_bat_168_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_24_bat_168_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_24_bat_168_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 24 ],\
       \"BatchSize\": 192,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_24_bat_192_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_24_bat_192_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_24_bat_192_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 24 ],\
       \"BatchSize\": 216,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_24_bat_216_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_24_bat_216_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_24_bat_216_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 28 ],\
       \"BatchSize\": 72,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_28_bat_72_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_28_bat_72_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_28_bat_72_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 28 ],\
       \"BatchSize\": 96,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_28_bat_96_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_28_bat_96_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_28_bat_96_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 28 ],\
       \"BatchSize\": 120,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_28_bat_120_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_28_bat_120_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_28_bat_120_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 28 ],\
       \"BatchSize\": 144,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_28_bat_144_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_28_bat_144_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_28_bat_144_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 28 ],\
       \"BatchSize\": 168,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_28_bat_168_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_28_bat_168_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_28_bat_168_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 28 ],\
       \"BatchSize\": 192,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_28_bat_192_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_28_bat_192_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_28_bat_192_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 28 ],\
       \"BatchSize\": 216,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_28_bat_216_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_28_bat_216_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_28_bat_216_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 32 ],\
       \"BatchSize\": 72,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_32_bat_72_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_32_bat_72_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_32_bat_72_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 32 ],\
       \"BatchSize\": 96,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_32_bat_96_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_32_bat_96_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_32_bat_96_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 32 ],\
       \"BatchSize\": 120,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_32_bat_120_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_32_bat_120_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_32_bat_120_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 32 ],\
       \"BatchSize\": 144,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_32_bat_144_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_32_bat_144_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_32_bat_144_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 32 ],\
       \"BatchSize\": 168,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_32_bat_168_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_32_bat_168_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_32_bat_168_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 32 ],\
       \"BatchSize\": 192,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_32_bat_192_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_32_bat_192_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_32_bat_192_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 32 ],\
       \"BatchSize\": 216,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_32_bat_216_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_32_bat_216_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_32_bat_216_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 36 ],\
       \"BatchSize\": 72,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_36_bat_72_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_36_bat_72_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_36_bat_72_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 36 ],\
       \"BatchSize\": 96,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_36_bat_96_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_36_bat_96_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_36_bat_96_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 36 ],\
       \"BatchSize\": 120,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_36_bat_120_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_36_bat_120_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_36_bat_120_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 36 ],\
       \"BatchSize\": 144,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_36_bat_144_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_36_bat_144_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_36_bat_144_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 36 ],\
       \"BatchSize\": 168,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_36_bat_168_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_36_bat_168_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_36_bat_168_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 36 ],\
       \"BatchSize\": 192,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_36_bat_192_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_36_bat_192_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_36_bat_192_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 36 ],\
       \"BatchSize\": 216,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_36_bat_216_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_36_bat_216_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_36_bat_216_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 40 ],\
       \"BatchSize\": 72,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_40_bat_72_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_40_bat_72_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_40_bat_72_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 40 ],\
       \"BatchSize\": 96,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_40_bat_96_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_40_bat_96_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_40_bat_96_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 40 ],\
       \"BatchSize\": 120,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_40_bat_120_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_40_bat_120_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_40_bat_120_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 40 ],\
       \"BatchSize\": 144,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_40_bat_144_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_40_bat_144_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_40_bat_144_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 40 ],\
       \"BatchSize\": 168,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_40_bat_168_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_40_bat_168_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_40_bat_168_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 40 ],\
       \"BatchSize\": 192,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_40_bat_192_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_40_bat_192_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_40_bat_192_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    },\
    {  \"Dimensions\": [ 40 ],\
       \"BatchSize\": 216,\
       \"Direction\": \"Inverse\",\
       \"Names\": {\
         \"Destroy\": \"destroy_fftx_iprdftbat_40_bat_216_APar_APar_CPU\",\
         \"Exec\": \"fftx_iprdftbat_40_bat_216_APar_APar_CPU\",\
         \"Init\": \"init_fftx_iprdftbat_40_bat_216_APar_APar_CPU\" },\
       \"Platform\": \"CPU\",\
       \"Precision\": \"Double\",\
       \"ReadStride\": \"APar\",\
       \"WriteStride\": \"APar\",\
       \"TransformType\": \"PRDFTBAT\"\
    }\
"
    // BEGIN generated mixed-stride registrations
    R"mixed(,
    { "Dimensions": [36], "BatchSize": 4,
      "Direction": "Inverse", "Names": {
        "Destroy": "destroy_fftx_iprdftbat_36_bat_4_AVec_APar_CPU", "Exec": "fftx_iprdftbat_36_bat_4_AVec_APar_CPU", "Init": "init_fftx_iprdftbat_36_bat_4_AVec_APar_CPU" },
      "Platform": "CPU", "Precision": "Double",
      "ReadStride": "AVec", "WriteStride": "APar", "TransformType": "PRDFTBAT" },
    { "Dimensions": [36], "BatchSize": 8,
      "Direction": "Inverse", "Names": {
        "Destroy": "destroy_fftx_iprdftbat_36_bat_8_AVec_APar_CPU", "Exec": "fftx_iprdftbat_36_bat_8_AVec_APar_CPU", "Init": "init_fftx_iprdftbat_36_bat_8_AVec_APar_CPU" },
      "Platform": "CPU", "Precision": "Double",
      "ReadStride": "AVec", "WriteStride": "APar", "TransformType": "PRDFTBAT" },
    { "Dimensions": [36], "BatchSize": 12,
      "Direction": "Inverse", "Names": {
        "Destroy": "destroy_fftx_iprdftbat_36_bat_12_AVec_APar_CPU", "Exec": "fftx_iprdftbat_36_bat_12_AVec_APar_CPU", "Init": "init_fftx_iprdftbat_36_bat_12_AVec_APar_CPU" },
      "Platform": "CPU", "Precision": "Double",
      "ReadStride": "AVec", "WriteStride": "APar", "TransformType": "PRDFTBAT" },
    { "Dimensions": [36], "BatchSize": 16,
      "Direction": "Inverse", "Names": {
        "Destroy": "destroy_fftx_iprdftbat_36_bat_16_AVec_APar_CPU", "Exec": "fftx_iprdftbat_36_bat_16_AVec_APar_CPU", "Init": "init_fftx_iprdftbat_36_bat_16_AVec_APar_CPU" },
      "Platform": "CPU", "Precision": "Double",
      "ReadStride": "AVec", "WriteStride": "APar", "TransformType": "PRDFTBAT" },
    { "Dimensions": [36], "BatchSize": 20,
      "Direction": "Inverse", "Names": {
        "Destroy": "destroy_fftx_iprdftbat_36_bat_20_AVec_APar_CPU", "Exec": "fftx_iprdftbat_36_bat_20_AVec_APar_CPU", "Init": "init_fftx_iprdftbat_36_bat_20_AVec_APar_CPU" },
      "Platform": "CPU", "Precision": "Double",
      "ReadStride": "AVec", "WriteStride": "APar", "TransformType": "PRDFTBAT" },
    { "Dimensions": [36], "BatchSize": 24,
      "Direction": "Inverse", "Names": {
        "Destroy": "destroy_fftx_iprdftbat_36_bat_24_AVec_APar_CPU", "Exec": "fftx_iprdftbat_36_bat_24_AVec_APar_CPU", "Init": "init_fftx_iprdftbat_36_bat_24_AVec_APar_CPU" },
      "Platform": "CPU", "Precision": "Double",
      "ReadStride": "AVec", "WriteStride": "APar", "TransformType": "PRDFTBAT" },
    { "Dimensions": [36], "BatchSize": 36,
      "Direction": "Inverse", "Names": {
        "Destroy": "destroy_fftx_iprdftbat_36_bat_36_AVec_APar_CPU", "Exec": "fftx_iprdftbat_36_bat_36_AVec_APar_CPU", "Init": "init_fftx_iprdftbat_36_bat_36_AVec_APar_CPU" },
      "Platform": "CPU", "Precision": "Double",
      "ReadStride": "AVec", "WriteStride": "APar", "TransformType": "PRDFTBAT" },
    { "Dimensions": [36], "BatchSize": 48,
      "Direction": "Inverse", "Names": {
        "Destroy": "destroy_fftx_iprdftbat_36_bat_48_AVec_APar_CPU", "Exec": "fftx_iprdftbat_36_bat_48_AVec_APar_CPU", "Init": "init_fftx_iprdftbat_36_bat_48_AVec_APar_CPU" },
      "Platform": "CPU", "Precision": "Double",
      "ReadStride": "AVec", "WriteStride": "APar", "TransformType": "PRDFTBAT" },
    { "Dimensions": [36], "BatchSize": 60,
      "Direction": "Inverse", "Names": {
        "Destroy": "destroy_fftx_iprdftbat_36_bat_60_AVec_APar_CPU", "Exec": "fftx_iprdftbat_36_bat_60_AVec_APar_CPU", "Init": "init_fftx_iprdftbat_36_bat_60_AVec_APar_CPU" },
      "Platform": "CPU", "Precision": "Double",
      "ReadStride": "AVec", "WriteStride": "APar", "TransformType": "PRDFTBAT" },
    { "Dimensions": [36], "BatchSize": 72,
      "Direction": "Inverse", "Names": {
        "Destroy": "destroy_fftx_iprdftbat_36_bat_72_AVec_APar_CPU", "Exec": "fftx_iprdftbat_36_bat_72_AVec_APar_CPU", "Init": "init_fftx_iprdftbat_36_bat_72_AVec_APar_CPU" },
      "Platform": "CPU", "Precision": "Double",
      "ReadStride": "AVec", "WriteStride": "APar", "TransformType": "PRDFTBAT" })mixed"
    // END generated mixed-stride registrations
    "    ]\
}\
!!END_METADATA!!";

//  The metadata table is compiled into the library (and thus readable by
//  scanning file, without having to load the library). Add a simple function to
//  get the metadata (for debug purposes).

char *fftx_iprdftbat_cpu_GetMetaData() {
  char *wp = (char *)malloc(strlen(fftx_iprdftbat_MetaData) + 1);
  if (wp != NULL) strcpy(wp, fftx_iprdftbat_MetaData);

  return wp;
}
