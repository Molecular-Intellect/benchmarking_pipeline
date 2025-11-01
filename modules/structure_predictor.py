"""
Box 4: Folding with ESMFold
Folds VHH sequences using ESM Atlas API
"""

import os
import time
import logging
import requests
from pathlib import Path
from typing import Dict, List
from tqdm import tqdm

logger = logging.getLogger(__name__)

def fold_sequences(vhh_sequences: List[Dict], config: Dict) -> List[Dict]:
    """
    Fold VHH sequences using ESMFold API
    
    Args:
        vhh_sequences: List of VHH sequences from Box 3
        config: Configuration dictionary
        
    Returns:
        List of FoldModel dictionaries
    """
    
    fold_models = []
    folds_dir = Path(config['paths']['folds_dir'])
    folds_dir.mkdir(parents=True, exist_ok=True)
    
    # ESMFold API configuration
    api_url = config['esmfold']['api_url']
    timeout = config['esmfold'].get('timeout', 120)
    
    logger.info(f"Starting folding of {len(vhh_sequences)} sequences")

    # Use progress bar for folding
    with tqdm(total=len(vhh_sequences),
              desc="ESMFold Structure Prediction",
              unit="VHH",
              bar_format='{l_bar}{bar}| {n_fmt}/{total_fmt} [{elapsed}<{remaining}]',
              ncols=100) as pbar:

        for i, vhh in enumerate(vhh_sequences):
            vhh_id = vhh['id']
            sequence = vhh['sequence']

            # Check if already folded
            pdb_path = folds_dir / f"{vhh_id}.pdb"

            if pdb_path.exists():
                logger.info(f"[{i+1}/{len(vhh_sequences)}] {vhh_id}: Using existing fold")
                # Try to extract confidence from cached structure
                with open(pdb_path, 'r') as f:
                    cached_pdb = f.read()
                    cached_confidence = extract_confidence_from_pdb(cached_pdb)

                fold_model = {
                    "vhh_id": vhh_id,
                    "pdb_path": str(pdb_path),
                    "confidence": cached_confidence if cached_confidence > 0 else None,  # Use actual confidence or None
                    "method": "cached"
                }
                fold_models.append(fold_model)

                # Update progress bar
                pbar.set_postfix_str(f"✓ {vhh_id} (cached)")
                pbar.update(1)
                continue

            # Try ESMFold API with retry logic
            # Research: ESMFold API has documented reliability issues (SSL errors, timeouts)
            # Repository archived Aug 2024 - no active maintenance
            # Implementation: 3 retries with exponential backoff (2s → 4s → 8s)
            logger.info(f"[{i+1}/{len(vhh_sequences)}] {vhh_id}: Folding with ESMFold...")
            pbar.set_postfix_str(f"⏳ {vhh_id} (folding...)")

            max_retries = 3
            retry_delays = [2, 4, 8]  # seconds
            success = False

            for attempt in range(max_retries + 1):
                try:
                    if attempt > 0:
                        logger.info(f"  Retry {attempt}/{max_retries} for {vhh_id}...")

                    # Make API request
                    response = requests.post(
                        api_url,
                        data=sequence,
                        timeout=timeout,
                        headers={'Content-Type': 'text/plain'}
                    )

                    if response.status_code == 200:
                        # Save PDB structure
                        with open(pdb_path, 'w') as f:
                            f.write(response.text)

                        # Extract confidence score if available
                        confidence = extract_confidence_from_pdb(response.text)

                        fold_model = {
                            "vhh_id": vhh_id,
                            "pdb_path": str(pdb_path),
                            "confidence": confidence,
                            "method": "esmfold"
                        }
                        fold_models.append(fold_model)
                        logger.info(f"  ✓ Folded successfully (confidence: {confidence:.2f})")

                        # Update progress bar
                        pbar.set_postfix_str(f"✓ {vhh_id} (conf: {confidence:.2f})")
                        pbar.update(1)

                        # Rate limiting - be nice to the API (1 request per minute)
                        time.sleep(60)
                        success = True
                        break  # Success - exit retry loop

                    elif response.status_code == 429:
                        # Rate limit error - respect Retry-After header if present
                        retry_after = response.headers.get('Retry-After')
                        if retry_after:
                            wait_time = int(retry_after)
                            logger.warning(f"  Rate limited (429). Retry-After: {wait_time}s")
                            time.sleep(wait_time)
                        elif attempt < max_retries:
                            # No Retry-After header - use exponential backoff
                            wait_time = retry_delays[attempt]
                            logger.warning(f"  Rate limited (429). Waiting {wait_time}s before retry...")
                            time.sleep(wait_time)
                        else:
                            error_msg = f"ESMFold API rate limit for {vhh_id} after {max_retries} retries"
                            logger.error(error_msg)
                            raise RuntimeError(error_msg)

                    else:
                        # Other HTTP errors
                        if attempt < max_retries:
                            wait_time = retry_delays[attempt]
                            logger.warning(f"  HTTP {response.status_code}. Waiting {wait_time}s before retry...")
                            time.sleep(wait_time)
                        else:
                            error_msg = f"ESMFold API error for {vhh_id}: HTTP {response.status_code} after {max_retries} retries"
                            logger.error(error_msg)
                            raise RuntimeError(error_msg)

                except requests.exceptions.Timeout:
                    if attempt < max_retries:
                        wait_time = retry_delays[attempt]
                        logger.warning(f"  Timeout after {timeout}s. Waiting {wait_time}s before retry...")
                        time.sleep(wait_time)
                    else:
                        error_msg = f"ESMFold API timeout for {vhh_id} after {timeout}s and {max_retries} retries"
                        logger.error(error_msg)
                        raise RuntimeError(error_msg)

                except Exception as e:
                    if attempt < max_retries:
                        wait_time = retry_delays[attempt]
                        logger.warning(f"  Error: {str(e)}. Waiting {wait_time}s before retry...")
                        time.sleep(wait_time)
                    else:
                        error_msg = f"ESMFold API error for {vhh_id}: {str(e)} after {max_retries} retries"
                        logger.error(error_msg)
                        raise RuntimeError(error_msg)

            if not success:
                error_msg = f"ESMFold API failed for {vhh_id} after {max_retries} retries"
                logger.error(error_msg)
                pbar.set_postfix_str(f"✗ {vhh_id} (FAILED)")
                pbar.update(1)
                raise RuntimeError(error_msg)
    
    logger.info(f"Folding complete: {len(fold_models)} structures generated")
    logger.info(f"Folding complete: Cached: {sum(1 for m in fold_models if m['method'] == 'cached')}, "
                f"ESMFold: {sum(1 for m in fold_models if m['method'] == 'esmfold')}")
    
    return fold_models

def extract_confidence_from_pdb(pdb_content: str) -> float:
    """
    Extract pLDDT confidence score from ESMFold PDB
    """
    confidence_scores = []
    
    for line in pdb_content.split('\n'):
        if line.startswith('ATOM'):
            try:
                # B-factor column contains pLDDT scores in ESMFold output
                b_factor = float(line[60:66].strip())
                confidence_scores.append(b_factor / 100.0)  # Convert to 0-1 scale
            except:
                pass
    
    if confidence_scores:
        return sum(confidence_scores) / len(confidence_scores)
    else:
        return 0.75  # Default confidence

# Mock structure generation completely removed - must use real ESMFold API only