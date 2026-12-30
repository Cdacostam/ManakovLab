<?php
/*
 * Largest number of nonlinear iterations per step of the L1 scheme for amplitudes 4 to 10 (Anderson depth 10).
 * Same problem as `verification_checks.py corner`, computed with the PHP core. At nu = 0.05 rounding decides how
 * close a run comes to the limit of 100 iterations, so the counts of the two implementations differ there.
 *
 *   php -d opcache.enable_cli=1 -d opcache.jit=tracing -d opcache.jit_buffer_size=128M src/php/tests/corner.php
 */
declare(strict_types=1);
require __DIR__ . '/../src/bootstrap.php';

use ManakovLab\Numerics\CaputoSolver;
use ManakovLab\Numerics\SimulationException;
use ManakovLab\Numerics\Solitons;

$one = static fn(float $t): float => 1.0;
$zero = static fn(float $t): float => 0.0;
$nus = [0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99];
echo "A     N    ", implode('', array_map(static fn($v) => str_pad("nu=$v", 10), $nus)), "\n";
foreach ([4.0, 6.0, 8.0, 10.0] as $A) {
    foreach ([64, 256] as $N) {
        $row = '';
        foreach ($nus as $nu) {
            $s = new CaputoSolver(40.0, 512, $nu, $one, $one, $zero, null);
            $Q = Solitons::manakov($s->x, 0.0, $A / 2, 0.0, Solitons::normalise([1.0, 0.0, 0.0, 0.7]), 0.0);
            try {
                $s->solve($Q, 1.0, $N, min(10.0, (2 - $nu) / $nu), 1, static function (...$a): void {});
                $row .= str_pad((string)$s->maxPicard, 10);
            } catch (SimulationException) {
                $row .= str_pad('stops', 10);
            }
        }
        echo str_pad((string)$A, 6), str_pad((string)$N, 5), $row, "\n";
    }
}
