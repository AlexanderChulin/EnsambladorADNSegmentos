section .data
LF equ 10
NULL equ 0
TRUE equ 1
FALSE equ 0
EXIT_SUCCESS equ 0
STDIN equ 0
STDOUT equ 1
STDERR equ 2

SYS_read equ 0
SYS_write equ 1
SYS_open equ 2
SYS_close equ 3
SYS_lseek equ 8
SYS_mmap equ 9
SYS_munmap equ 11
SYS_exit equ 60
SYS_creat equ 85

; Constantes para lseek/mmap
SEEK_SET equ 0
SEEK_END equ 2
PROT_READ equ 1
PROT_WRITE equ 2
MAP_PRIVATE equ 2
MAP_ANONYMOUS equ 32

; Flags para apertura de archivos
O_CREAT equ 0x40
O_TRUNC equ 0x200
O_RDONLY equ 000000q
O_WRONLY equ 000001q
O_RDWR equ 000002q

; Permisos de archivo
S_IRUSR equ 00400q
S_IWUSR equ 00200q
S_IXUSR equ 00100q

BUFF_SIZE equ 8192
MAX_SEGMENTS equ 500000
MAX_WORD_SIZE equ 20

; VARIABLES Y MENSAJES DEL PROGRAMA
newLine db LF, NULL

header db LF, "=== PROCESADOR DE SECUENCIAS DE ADN - E.COLI ===", LF, LF, NULL

; Nombres de archivos
inputFileName db "E.COLI.FNA", NULL
outputFileName db "segmentos_ordenados.txt", NULL
countFileName db "conteo_segmentos.txt", NULL

; Mensajes para interacción con el usuario
promptMsg db "Ingrese el tamaño de palabra (1-20): ", NULL
headerMsg db LF, "=== INFORMACIÓN EXTRAÍDA DEL ARCHIVO ===", LF, NULL
accessIdMsg db "Identificador de acceso: ", NULL
strainMsg db "Cepa específica: ", NULL
typeMsg db "Tipo de dato genómico: ", NULL
errorCharMsg db "ERROR: Carácter inválido encontrado en línea ", NULL

; Mensajes de progreso
processingMsg db LF, "Procesando secuencias de ADN...", LF, NULL
sortingMsg db "Ordenando segmentos por valor ASCII...", LF, NULL
writingMsg db "Escribiendo archivo de salida...", LF, NULL
countingMsg db "Leyendo segmentos_ordenados.txt y generando conteo_segmentos.txt...", LF, NULL
segmentsTotalMsg db "Segmentos generados: ", NULL
doneMsg db LF, "=== PROCESO COMPLETADO EXITOSAMENTE ===", LF, NULL

; Mensajes de error
errMsgOpen db "ERROR: No se pudo abrir el archivo de entrada.", LF, NULL
errMsgRead db "ERROR: No se pudo leer el archivo.", LF, NULL
errMsgWrite db "ERROR: No se pudo escribir en el archivo.", LF, NULL
errMsgCreate db "ERROR: No se pudo crear el archivo de salida.", LF, NULL
errMsgInvalidChar db "ERROR: Carácter inválido en secuencia de ADN.", LF, NULL
errMsgMemory db "ERROR: No se pudo reservar memoria para segmentos.", LF, NULL

inputFileDesc dq 0
outputFileDesc dq 0
segmentsFileDesc dq 0
countFileDesc dq 0

accessId times 50 db 0
strain times 100 db 0
dataType times 50 db 0
wordSize dq 0
currentLine dq 1
segmentRunCount dq 0
hasPreviousSegment dq 0
inputFileSize dq 0
segmentsPtr dq 0
segmentsCapacity dq 0
segmentsBytes dq 0

comma db ",", NULL
outputNewline db LF, NULL
countSeparator db " -> ", NULL

completeGenomeStr db "Genoma completo", NULL

section .bss
readBuffer resb BUFF_SIZE
inputBuffer resb 10
currentSequence resb 100
segmentCount resq 1
tempSegment resb MAX_WORD_SIZE
countReadBuffer resb 128
countPreviousBuffer resb 128
countSummaryBuffer resb 256
countNumberBuffer resb 32

section .text
global _start

_start:
    
    mov rdi, header
    call printStr
    
    call openInputFile
    cmp rax, 0
    jl errorOnOpen
    
    call parseHeader
    
    call getWordSize

    call allocateSegmentStorage
    cmp rax, 0
    jl errorOnMemory
    
    call processSequences

    mov rdi, segmentsTotalMsg
    call printStr
    mov rax, qword [segmentCount]
    call printNumber
    mov rdi, newLine
    call printStr
    
    call sortSegments
    
    call writeOutput

    call countGeneratedSegments
    
    call closeFiles
    
    mov rdi, doneMsg
    call printStr
    
    jmp last

; ENTRADA: Ninguna (usa inputFileName)
; SALIDA: rax = descriptor de archivo (>0 si exitoso, <0 si error)
openInputFile:
    mov rax, SYS_open
    mov rdi, inputFileName
    mov rsi, O_RDONLY
    syscall
    
    cmp rax, 0
    jl errorOnOpenFile
    
    mov qword [inputFileDesc], rax

    mov rax, SYS_lseek
    mov rdi, qword [inputFileDesc]
    mov rsi, 0
    mov rdx, SEEK_END
    syscall
    cmp rax, 0
    jl openInputFileSizeFallback
    mov qword [inputFileSize], rax

    mov rax, SYS_lseek
    mov rdi, qword [inputFileDesc]
    mov rsi, 0
    mov rdx, SEEK_SET
    syscall
    ret

openInputFileSizeFallback:
    mov qword [inputFileSize], MAX_SEGMENTS
    ret

errorOnOpenFile:
    mov rdi, errMsgOpen
    call printStr
    ret

; FORMATO ESPERADO: >U00096.3 Escherichia coli str. K-12 substr. MG1655, complete genome
; ENTRADA: Archivo ya abierto
; SALIDA: Variables accessId, strain, dataType llenas
parseHeader:
    mov rax, SYS_read
    mov rdi, qword [inputFileDesc]
    mov rsi, readBuffer
    mov rdx, 200
    syscall
    
    mov rsi, readBuffer
    mov rcx, 0
findNewline:
    cmp byte [rsi + rcx], LF
    je foundNewline
    inc rcx
    cmp rcx, 200
    jl findNewline

foundNewline:
    mov byte [rsi + rcx], NULL
    
    mov rdi, headerMsg
    call printStr
    
    mov rsi, readBuffer
    inc rsi
    
    mov rdi, accessId
    call extractUntilSpace
    
    mov rdi, accessIdMsg
    call printStr
    mov rdi, accessId
    call printStr
    mov rdi, newLine
    call printStr
    
    mov rsi, readBuffer
    call findStrainInfo
    
    mov rdi, strainMsg
    call printStr
    mov rdi, strain
    call printStr
    mov rdi, newLine
    call printStr
    
    mov rsi, dataType
    mov rdi, completeGenomeStr
    call strcpy
    
    mov rdi, typeMsg
    call printStr
    mov rdi, dataType
    call printStr
    mov rdi, newLine
    call printStr
    
    ret

; ENTRADA: rsi = puntero a cadena fuente, rdi = puntero a destino
; SALIDA: Cadena extraída en destino, rsi actualizado después del espacio
extractUntilSpace:
    push rbx
    mov rbx, 0
    
extractLoop:
    mov al, byte [rsi + rbx]
    cmp al, ' '
    je extractDone
    cmp al, NULL
    je extractDone
    
    mov byte [rdi + rbx], al
    inc rbx
    jmp extractLoop

extractDone:
    mov byte [rdi + rbx], NULL
    add rsi, rbx
    inc rsi
    pop rbx
    ret

; ENTRADA: rsi = puntero al buffer del header
; SALIDA: Variable strain llena con la información de cepa
findStrainInfo:
    push rbx
    push rcx
    mov rbx, 0
    
findStr:
    cmp byte [rsi + rbx], 's'
    jne continueSearch
    cmp byte [rsi + rbx + 1], 't'
    jne continueSearch
    cmp byte [rsi + rbx + 2], 'r'
    jne continueSearch
    cmp byte [rsi + rbx + 3], '.'
    je foundStr
    
continueSearch:
    inc rbx
    cmp rbx, 150
    jl findStr
    jmp notFound

foundStr:
    add rbx, 5
    mov rcx, 0
    mov rdi, strain
    
extractStrain:
    lea rdx, [rbx + rcx]
    mov al, byte [rsi + rdx]
    cmp al, ','
    je strainDone
    cmp al, NULL
    je strainDone
    
    mov byte [rdi + rcx], al
    inc rcx
    jmp extractStrain

strainDone:
    mov byte [rdi + rcx], NULL

notFound:
    pop rcx
    pop rbx
    ret

; ENTRADA: rdi = cadena fuente, rsi = cadena destino
; SALIDA: Cadena copiada en destino
strcpy:
    push rbx
    mov rbx, 0
    
strcpyLoop:
    mov al, byte [rdi + rbx]
    mov byte [rsi + rbx], al
    cmp al, NULL
    je strcpyDone
    inc rbx
    jmp strcpyLoop

strcpyDone:
    pop rbx
    ret

; ENTRADA: Ninguna (lee desde teclado)
; SALIDA: Variable wordSize contiene el valor ingresado
getWordSize:
    mov rdi, promptMsg
    call printStr
    
    mov rax, SYS_read
    mov rdi, STDIN
    mov rsi, inputBuffer
    mov rdx, 10
    syscall
    
    mov rsi, inputBuffer
    call stringToInt
    mov qword [wordSize], rax
    ret

; ENTRADA: inputFileSize y wordSize
; SALIDA: rax = 0 si exitoso, -1 si error
allocateSegmentStorage:
    push rbx

    mov rax, qword [inputFileSize]
    cmp rax, 1
    jge allocCapacityReady
    mov rax, 1

allocCapacityReady:
    mov qword [segmentsCapacity], rax

    mov rbx, qword [wordSize]
    imul rax, rbx
    cmp rax, 1
    jge allocBytesReady
    mov rax, 1

allocBytesReady:
    mov qword [segmentsBytes], rax

    mov rax, SYS_mmap
    mov rdi, 0
    mov rsi, qword [segmentsBytes]
    mov rdx, PROT_READ|PROT_WRITE
    mov r10, MAP_PRIVATE|MAP_ANONYMOUS
    mov r8, -1
    mov r9, 0
    syscall

    cmp rax, 0
    jl allocFailed

    mov qword [segmentsPtr], rax
    xor rax, rax
    pop rbx
    ret

allocFailed:
    mov qword [segmentsPtr], 0
    mov rax, -1
    pop rbx
    ret

; ENTRADA: rsi = puntero a cadena de dígitos
; SALIDA: rax = número entero convertido
stringToInt:
    push rbx
    push rcx
    mov rax, 0
    mov rbx, 0
    xor rcx, rcx
    
stringToIntLoop:
    mov cl, byte [rsi + rbx]
    cmp cl, '0'
    jl stringToIntDone
    cmp cl, '9'
    jg stringToIntDone
    
    sub cl, '0'
    imul rax, 10
    add rax, rcx
    inc rbx
    jmp stringToIntLoop

stringToIntDone:
    pop rcx
    pop rbx
    ret

; ENTRADA: Archivo abierto, wordSize establecido
; SALIDA: Array segments lleno con todos los segmentos encontrados
processSequences:
    mov rdi, processingMsg
    call printStr
    
    mov qword [segmentCount], 0
    mov qword [currentLine], 2
    
readLoop:
    call readNextLine
    cmp rax, 0
    jl processSequencesDone
    je skipLine
    
    call validateSequence
    cmp rax, 0
    je skipLine
    
    call processLineWithWindow
    
skipLine:
    inc qword [currentLine]
    jmp readLoop
    
processSequencesDone:
    ret

; ENTRADA: Archivo abierto
; SALIDA: rax = longitud de línea leída, currentSequence = línea leída
readNextLine:
    push rbx
    push rcx
    
    mov rbx, 0
    
readChar:
    mov rax, SYS_read
    mov rdi, qword [inputFileDesc]
    lea rsi, [currentSequence + rbx]
    mov rdx, 1
    syscall
    
    cmp rax, 0
    jle endOfFile
    
    mov al, byte [currentSequence + rbx]
    cmp al, LF
    je lineComplete
    
    inc rbx
    cmp rbx, 80
    jl readChar
    
lineComplete:
    mov byte [currentSequence + rbx], NULL
    mov rax, rbx
    jmp readNextLineExit
    
endOfFile:
    mov rax, -1
    
readNextLineExit:
    pop rcx
    pop rbx
    ret

; ENTRADA: currentSequence contiene la secuencia a validar
; SALIDA: rax = 1 si válida, 0 si inválida
validateSequence:
    push rbx
    mov rbx, 0
    mov rsi, currentSequence
    
checkChar:
    mov al, byte [rsi + rbx]
    cmp al, NULL
    je valid
    
    cmp al, 'G'
    je validChar
    cmp al, 'C'
    je validChar
    cmp al, 'T'
    je validChar
    cmp al, 'A'
    je validChar
    
    mov rdi, errorCharMsg
    call printStr
    mov rax, qword [currentLine]
    call printNumber
    mov rdi, newLine
    call printStr
    
    mov rax, 0
    jmp validateSequenceExit
    
validChar:
    inc rbx
    jmp checkChar
    
valid:
    mov rax, 1
    
validateSequenceExit:
    pop rbx
    ret

; ALGORITMO: Toma segmentos de tamaño wordSize, luego desliza 1 posición
; ENTRADA: currentSequence contiene la secuencia, wordSize establecido
; SALIDA: Segmentos agregados al array segments
processLineWithWindow:
    push rbx
    push rcx
    push rdx
    
    mov rbx, 0
    mov rsi, currentSequence
    call strlen
    mov rcx, rax
    
slideWindow:
    mov rdx, qword [wordSize]
    add rdx, rbx
    cmp rdx, rcx
    jg processLineWithWindowDone
    
    mov rsi, currentSequence
    call extractSegment
    
    call addSegment
    
    inc rbx
    jmp slideWindow
    
processLineWithWindowDone:
    pop rdx
    pop rcx
    pop rbx
    ret

; ENTRADA: rsi = secuencia, rbx = posición inicial, wordSize = tamaño
; SALIDA: tempSegment contiene el segmento extraído
extractSegment:
    push rbx
    push rcx
    push rdx
    
    mov rcx, 0
    mov rdx, qword [wordSize]
    mov rdi, tempSegment
    
extractSegmentLoop:
    cmp rcx, rdx
    jge extractSegmentDone
    
    lea r8, [rbx + rcx]
    mov al, byte [rsi + r8]
    mov byte [rdi + rcx], al
    inc rcx
    jmp extractSegmentLoop
    
extractSegmentDone:
    pop rdx
    pop rcx
    pop rbx
    ret

; ENTRADA: tempSegment contiene el segmento a agregar
; SALIDA: Segmento agregado al array segments, segmentCount incrementado
addSegment:
    push rbx
    push rcx
    push rdx
    push rsi
    
    mov rax, qword [segmentCount]
    cmp rax, qword [segmentsCapacity]
    jge arrayFull

    mov rbx, qword [wordSize]
    mov rdx, rax
    imul rdx, rbx
    
    mov rdi, qword [segmentsPtr]
    add rdi, rdx
    
    mov rsi, tempSegment
    mov rcx, qword [wordSize]
    
copyLoop:
    mov al, byte [rsi]
    mov byte [rdi], al
    inc rsi
    inc rdi
    loop copyLoop

    inc qword [segmentCount]
    
arrayFull:
    pop rsi
    pop rdx
    pop rcx
    pop rbx
    ret

; ALGORITMO: Comb sort (mejorado frente a bubble sort para grandes volúmenes)
; ENTRADA: Array segments lleno, segmentCount establecido
; SALIDA: Array segments ordenado alfabéticamente
sortSegments:
    mov rdi, sortingMsg
    call printStr

    push rbx
    push rcx
    push rdx
    push r12
    push r13
    push r14
    push r15

    mov r12, qword [segmentCount]
    cmp r12, 2
    jl sortSegmentsDone

    mov r13, r12
    mov r14, 1

combPass:
    mov rax, r13
    imul rax, 10
    xor rdx, rdx
    mov rbx, 13
    div rbx
    cmp rax, 1
    jge combGapReady
    mov rax, 1

combGapReady:
    mov r13, rax
    xor r14, r14
    xor r15, r15

combInner:
    mov rax, r15
    add rax, r13
    cmp rax, r12
    jge combCheckContinue

    mov rbx, r15
    mov rdx, r13
    call compareSegmentsGap
    cmp rax, 0
    jle combNoSwap

    mov rbx, r15
    mov rdx, r13
    call swapSegmentsGap
    mov r14, 1

combNoSwap:
    inc r15
    jmp combInner

combCheckContinue:
    cmp r13, 1
    jg combPass
    cmp r14, 1
    je combPass

sortSegmentsDone:
    pop r15
    pop r14
    pop r13
    pop r12
    pop rdx
    pop rcx
    pop rbx
    ret

; ENTRADA: rbx = índice i, rdx = gap
; SALIDA: rax = -1,0,1 según compareFixedSegments
compareSegmentsGap:
    push rbx
    push rdx
    push rsi
    push rdi
    push r8
    push r9

    mov rax, qword [wordSize]

    mov r8, rbx
    imul r8, rax

    mov r9, rbx
    add r9, rdx
    imul r9, rax

    mov rax, qword [segmentsPtr]
    lea rsi, [rax + r8]
    lea rdi, [rax + r9]
    call compareFixedSegments

    pop r9
    pop r8
    pop rdi
    pop rsi
    pop rdx
    pop rbx
    ret

; ENTRADA: rsi = primera cadena, rdi = segunda cadena
; SALIDA: rax = -1 si primera < segunda, 0 si iguales, 1 si primera > segunda
compareFixedSegments:
    push rbx
    push rcx

    xor rbx, rbx
    mov rcx, qword [wordSize]

compareFixedLoop:
    cmp rbx, rcx
    jge compareFixedEqual

    mov al, byte [rsi + rbx]
    mov dl, byte [rdi + rbx]
    cmp al, dl
    jl compareFixedLess
    jg compareFixedGreater

    inc rbx
    jmp compareFixedLoop

compareFixedLess:
    mov rax, -1
    jmp compareFixedExit

compareFixedGreater:
    mov rax, 1
    jmp compareFixedExit

compareFixedEqual:
    mov rax, 0

compareFixedExit:
    pop rcx
    pop rbx
    ret

; ENTRADA: rbx = índice i, rdx = gap
; SALIDA: Segmentos intercambiados
swapSegmentsGap:
    push rbx
    push rcx
    push rdx
    push rsi
    push rdi
    push r8
    push r9

    mov rax, qword [wordSize]

    mov r8, rbx
    imul r8, rax

    mov r9, rbx
    add r9, rdx
    imul r9, rax

    mov rax, qword [segmentsPtr]
    lea rsi, [rax + r8]
    lea rdi, [rax + r9]
    mov rdx, qword [wordSize]

    mov rcx, rdx
    mov r8, rsi
    mov r9, tempSegment
swapCopy1:
    mov al, byte [r8]
    mov byte [r9], al
    inc r8
    inc r9
    loop swapCopy1

    mov rcx, rdx
    mov r8, rdi
    mov r9, rsi
swapCopy2:
    mov al, byte [r8]
    mov byte [r9], al
    inc r8
    inc r9
    loop swapCopy2

    mov rcx, rdx
    mov r8, tempSegment
    mov r9, rdi
swapCopy3:
    mov al, byte [r8]
    mov byte [r9], al
    inc r8
    inc r9
    loop swapCopy3

    pop r9
    pop r8
    pop rdi
    pop rsi
    pop rdx
    pop rcx
    pop rbx
    ret

; ENTRADA: rsi = primera cadena, rdi = segunda cadena
; SALIDA: rax = -1 si primera < segunda, 0 si iguales, 1 si primera > segunda
strcmp:
    push rbx
    mov rbx, 0
    
strcmpLoop:
    mov al, byte [rsi + rbx]
    mov cl, byte [rdi + rbx]
    
    cmp al, cl
    jl strcmpLess
    jg strcmpGreater
    
    cmp al, NULL
    je strcmpEqual
    
    inc rbx
    jmp strcmpLoop
    
strcmpLess:
    mov rax, -1
    jmp strcmpExit
    
strcmpGreater:
    mov rax, 1
    jmp strcmpExit
    
strcmpEqual:
    mov rax, 0
    
strcmpExit:
    pop rbx
    ret

; ENTRADA: rbx = índice del primer segmento
; SALIDA: Segmentos intercambiados en el array
swapSegments:
    mov rdx, 1
    jmp swapSegmentsGap

; FORMATO: Cada segmento en una línea, caracteres separados por comas
; ENTRADA: Array segments ordenado, segmentCount establecido
; SALIDA: Archivo segmentos_ordenados.txt creado
writeOutput:
    mov rdi, writingMsg
    call printStr
    
    mov rax, SYS_creat
    mov rdi, outputFileName
    mov rsi, S_IRUSR|S_IWUSR
    syscall
    cmp rax, 0
    jl errorOnCreate
    mov qword [outputFileDesc], rax
    
    mov rbx, 0
    
writeLoop:
    cmp rbx, qword [segmentCount]
    jge writeOutputDone
    
    mov rax, qword [wordSize]
    mov rdx, rbx
    imul rdx, rax
    mov rax, qword [segmentsPtr]
    lea rsi, [rax + rdx]
    
    call writeSegmentWithCommas
    
    mov rax, SYS_write
    mov rdi, qword [outputFileDesc]
    mov rsi, outputNewline
    mov rdx, 1
    syscall
    
    inc rbx
    jmp writeLoop
    
writeOutputDone:
    mov rax, SYS_close
    mov rdi, qword [outputFileDesc]
    syscall
    mov qword [outputFileDesc], 0
    ret
    
errorOnCreate:
    mov rdi, errMsgCreate
    call printStr
    ret

; ENTRADA: Archivo de segmentos ya generado por writeOutput
; SALIDA: Archivo conteo_segmentos.txt creado y contenido mostrado en terminal
countGeneratedSegments:
    mov rdi, countingMsg
    call printStr

    mov rax, SYS_open
    mov rdi, outputFileName
    mov rsi, O_RDONLY
    syscall
    cmp rax, 0
    jl countGeneratedSegmentsDone
    mov qword [segmentsFileDesc], rax

    mov rax, SYS_creat
    mov rdi, countFileName
    mov rsi, S_IRUSR|S_IWUSR
    syscall
    cmp rax, 0
    jl countGeneratedSegmentsCloseInput
    mov qword [countFileDesc], rax

    mov qword [segmentRunCount], 0
    mov qword [hasPreviousSegment], 0

countReadLoop:
    call readCountLine
    cmp rax, 0
    jl countGeneratedSegmentsCloseAll
    je countFlushAndFinish

    cmp qword [hasPreviousSegment], 0
    je countFirstLine

    mov rsi, countPreviousBuffer
    mov rdi, countReadBuffer
    call strcmp
    cmp rax, 0
    je countSameSegment

    call writeCountEntry
    mov rdi, countReadBuffer
    mov rsi, countPreviousBuffer
    call strcpy
    mov qword [segmentRunCount], 1
    jmp countReadLoop

countSameSegment:
    inc qword [segmentRunCount]
    jmp countReadLoop

countFirstLine:
    mov rdi, countReadBuffer
    mov rsi, countPreviousBuffer
    call strcpy
    mov qword [segmentRunCount], 1
    mov qword [hasPreviousSegment], 1
    jmp countReadLoop

countFlushAndFinish:
    cmp qword [hasPreviousSegment], 0
    je countGeneratedSegmentsCloseAll
    call writeCountEntry

countGeneratedSegmentsCloseAll:
    mov rax, SYS_close
    mov rdi, qword [segmentsFileDesc]
    cmp rdi, 2
    jle skipCloseSegments
    syscall
skipCloseSegments:
    mov qword [segmentsFileDesc], 0

    mov rax, SYS_close
    mov rdi, qword [countFileDesc]
    cmp rdi, 2
    jle skipCloseCount
    syscall
skipCloseCount:
    mov qword [countFileDesc], 0

countGeneratedSegmentsDone:
    ret

countGeneratedSegmentsCloseInput:
    mov rax, SYS_close
    mov rdi, qword [segmentsFileDesc]
    cmp rdi, 2
    jle countGeneratedSegmentsDone
    syscall
    mov qword [segmentsFileDesc], 0
    jmp countGeneratedSegmentsDone

; ENTRADA: segmentsFileDesc apunta al archivo abierto
; SALIDA: rax = longitud de línea, 0 en EOF
readCountLine:
    push rbx
    mov rbx, 0

readCountChar:
    mov rax, SYS_read
    mov rdi, qword [segmentsFileDesc]
    lea rsi, [countReadBuffer + rbx]
    mov rdx, 1
    syscall

    cmp rax, 0
    je readCountEOF

    mov al, byte [countReadBuffer + rbx]
    cmp al, LF
    je readCountDone

    inc rbx
    cmp rbx, 120
    jl readCountChar

readCountDone:
    mov byte [countReadBuffer + rbx], NULL
    mov rax, rbx
    pop rbx
    ret

readCountEOF:
    cmp rbx, 0
    je readCountEOFOnly
    mov byte [countReadBuffer + rbx], NULL
    mov rax, rbx
    pop rbx
    ret

readCountEOFOnly:
    mov rax, 0
    pop rbx
    ret

; FORMATO: segmento -> cantidad
writeCountEntry:
    push rbx
    push rcx
    push rdx
    push rsi
    push rdi

    mov rdi, countPreviousBuffer
    mov rsi, countSummaryBuffer
    call strcpy

    mov rsi, countSummaryBuffer
    call strlen
    lea rsi, [countSummaryBuffer + rax]
    mov rdi, countSeparator
    call strcpy

    mov rax, qword [segmentRunCount]
    mov rdi, countNumberBuffer
    call u64ToStr

    mov rsi, countSummaryBuffer
    call strlen
    lea rsi, [countSummaryBuffer + rax]
    mov rdi, countNumberBuffer
    call strcpy

    mov rsi, countSummaryBuffer
    call strlen
    lea rsi, [countSummaryBuffer + rax]
    mov rdi, outputNewline
    call strcpy

    mov rdi, countSummaryBuffer
    call printStr

    mov rax, SYS_write
    mov rdi, qword [countFileDesc]
    mov rsi, countSummaryBuffer
    call strlen
    mov rdx, rax
    mov rax, SYS_write
    syscall

    pop rdi
    pop rsi
    pop rdx
    pop rcx
    pop rbx
    ret

; ENTRADA: rax = valor, rdi = buffer destino
; SALIDA: buffer terminado en NULL
u64ToStr:
    push rbx
    push rcx
    push rdx
    push rsi

    mov rbx, 10
    xor rcx, rcx
    cmp rax, 0
    jne u64ToStrLoop

    mov byte [rdi], '0'
    mov byte [rdi + 1], NULL
    mov rax, 1
    jmp u64ToStrDone

u64ToStrLoop:
    xor rdx, rdx
    div rbx
    push rdx
    inc rcx
    cmp rax, 0
    jne u64ToStrLoop

    mov r8, rcx
    mov rsi, rdi

u64ToStrPopLoop:
    pop rdx
    add dl, '0'
    mov byte [rsi], dl
    inc rsi
    loop u64ToStrPopLoop
    mov byte [rsi], NULL
    mov rax, r8

u64ToStrDone:
    pop rsi
    pop rdx
    pop rcx
    pop rbx
    ret

; FORMATO: C,A,R,A,C (no coma después del último carácter)
; ENTRADA: rsi = dirección del segmento
; SALIDA: Segmento escrito al archivo con formato requerido
writeSegmentWithCommas:
    push rbx
    push rcx
    push rdx
    push rsi
    
    mov rcx, 0
    
writeChar:
    cmp rcx, qword [wordSize]
    jge segmentDone
    
    mov rdx, rsi
    add rdx, rcx
    
    mov rax, SYS_write
    mov rdi, qword [outputFileDesc]
    push rcx
    push rsi
    mov rsi, rdx
    mov rdx, 1
    syscall
    pop rsi
    pop rcx
    
    inc rcx
    cmp rcx, qword [wordSize]
    jge segmentDone
    
    mov rax, SYS_write
    mov rdi, qword [outputFileDesc]
    push rcx
    push rsi
    mov rsi, comma
    mov rdx, 1
    syscall
    pop rsi
    pop rcx
    
    jmp writeChar
    
segmentDone:
    pop rsi
    pop rdx
    pop rcx
    pop rbx
    ret

; ENTRADA: Descriptores de archivo en inputFileDesc y outputFileDesc
; SALIDA: Archivos cerrados
closeFiles:
    mov rax, SYS_close
    mov rdi, qword [inputFileDesc]
    cmp rdi, 2
    jle skipCloseInputFinal
    syscall
skipCloseInputFinal:
    
    mov rax, SYS_close
    mov rdi, qword [outputFileDesc]
    cmp rdi, 2
    jle skipCloseOutputFinal
    syscall
skipCloseOutputFinal:

    mov rax, SYS_close
    mov rdi, qword [segmentsFileDesc]
    cmp rdi, 2
    jle skipCloseSegmentsFinal
    syscall
skipCloseSegmentsFinal:

    mov rax, SYS_close
    mov rdi, qword [countFileDesc]
    cmp rdi, 2
    jle skipCloseCountFinal
    syscall
skipCloseCountFinal:

    mov rdi, qword [segmentsPtr]
    cmp rdi, 0
    je skipMunmapSegments
    mov rax, SYS_munmap
    mov rsi, qword [segmentsBytes]
    syscall
    mov qword [segmentsPtr], 0
    mov qword [segmentsBytes], 0
    mov qword [segmentsCapacity], 0
skipMunmapSegments:
    
    ret

; ENTRADA: rsi = puntero a la cadena
; SALIDA: rax = longitud de la cadena (sin contar el NULL)
strlen:
    push rbx
    mov rbx, 0
    
strlenLoop:
    cmp byte [rsi + rbx], NULL
    je strlenDone
    inc rbx
    jmp strlenLoop
    
strlenDone:
    mov rax, rbx
    pop rbx
    ret

; ENTRADA: rax = número a mostrar
; SALIDA: Número mostrado en pantalla
printNumber:
    push rbx
    push rcx
    push rdx
    
    mov rbx, 10
    mov rcx, 0
    
divLoop:
    mov rdx, 0
    div rbx
    add rdx, '0'
    push rdx
    inc rcx
    cmp rax, 0
    jne divLoop
    
printLoop:
    pop rax
    mov byte [tempSegment], al
    mov rax, SYS_write
    mov rdi, STDOUT
    mov rsi, tempSegment
    mov rdx, 1
    push rcx
    syscall
    pop rcx
    loop printLoop
    
    pop rdx
    pop rcx
    pop rbx
    ret

; MANEJO DE ERRORES Y SALIDA
errorOnOpen:
    mov rdi, errMsgOpen
    call printStr
    jmp last

errorOnRead:
    mov rdi, errMsgRead
    call printStr
    jmp last

errorOnWrite:
    mov rdi, errMsgWrite
    call printStr
    jmp last

errorOnMemory:
    mov rdi, errMsgMemory
    call printStr
    jmp last

; ETIQUETA LAST REQUERIDA - Salida del programa
last:
    mov rax, SYS_exit
    mov rdi, EXIT_SUCCESS
    syscall

; ENTRADA: rdi = puntero a la cadena a mostrar
; SALIDA: Cadena mostrada en pantalla
global printStr
printStr:
    push rbx
    
    mov rbx, rdi
    mov rdx, 0
    
strCountL:
    cmp byte [rbx], NULL
    je strDone
    inc rdx
    inc rbx
    jmp strCountL

strDone:
    cmp rdx, 0
    je ptrDone
    
    mov rax, SYS_write
    mov rsi, rdi
    mov rdi, STDOUT
    syscall

ptrDone:
    pop rbx
    ret