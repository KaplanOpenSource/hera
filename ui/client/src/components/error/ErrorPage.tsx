import { Box, Button, Typography } from '@mui/material';
import { useEffect, useRef, useState } from 'react';
import { buildNumber } from '../../buildNumber';
import { useServerUserStore } from '../../stores/useServerUserStore';

enum CopyState {
  NotCopied = 'notCopied',
  Copied = 'copied',
  ByHand = 'byHand',
}

// The error text and its stack; Chrome's stack already starts with the text, Firefox's does not.
const describeError = (error: unknown) => {
  const text = String(error);
  if (!(error instanceof Error) || !error.stack) {
    return text;
  }
  if (error.stack.includes(text)) {
    return error.stack;
  }
  return `${text}\n${error.stack}`;
};

export const ErrorPage = ({
  error,
  time,
  address,
  componentStack,
}: {
  error: unknown,
  time: Date,
  address: string,
  componentStack: string | null,
}) => {
  const heraVersion = useServerUserStore((s) => s.heraVersion);
  const [detailsOpen, setDetailsOpen] = useState(false);
  const [copyState, setCopyState] = useState(CopyState.NotCopied);
  const [selectRequests, setSelectRequests] = useState(0);
  const detailsRef = useRef<HTMLElement>(null);

  // Runs after the details are drawn, so there is text to select.
  useEffect(() => {
    if (selectRequests > 0 && detailsRef.current) {
      window.getSelection()?.selectAllChildren(detailsRef.current);
    }
  }, [selectRequests]);

  const details = [
    describeError(error),
    `Components:\n${(componentStack ?? 'unknown').replace(/^\n/, '')}`,
    [
      `Version: hera ${heraVersion ?? 'unknown'} | build ${buildNumber}`,
      `Browser: ${navigator.userAgent}`,
      `Address: ${address}`,
      `Time: ${time.toISOString()}`,
    ].join('\n'),
  ].join('\n\n');

  const selectForCopyByHand = () => {
    setDetailsOpen(true);
    setCopyState(CopyState.ByHand);
    setSelectRequests((count) => count + 1);
  };

  const copyDetails = async () => {
    // Browsers remove the clipboard on plain http from another machine.
    if (!navigator.clipboard) {
      selectForCopyByHand();
      return;
    }
    try {
      await navigator.clipboard.writeText(details);
      setCopyState(CopyState.Copied);
    } catch (e) {
      console.error('[ErrorPage] copy failed:', e);
      selectForCopyByHand();
    }
  };

  let detailsLabel = 'Show details';
  if (detailsOpen) {
    detailsLabel = 'Hide details';
  }
  let copyLabel = 'Copy';
  if (copyState === CopyState.Copied) {
    copyLabel = 'Copied';
  }

  return (
    <Box
      sx={{
        minHeight: '100vh',
        boxSizing: 'border-box',
        p: 2,
        display: 'flex',
        flexDirection: 'column',
        alignItems: 'center',
        justifyContent: 'center',
        gap: 2,
      }}
    >
      <Typography variant="h6" role="alert">Hera hit an error</Typography>
      <Box sx={{ display: 'flex', gap: 1 }}>
        <Button variant="contained" onClick={() => window.location.reload()}>Reload</Button>
        <Button onClick={() => setDetailsOpen(!detailsOpen)}>{detailsLabel}</Button>
        <Button onClick={copyDetails}>{copyLabel}</Button>
      </Box>
      {detailsOpen && copyState === CopyState.ByHand && (
        <Typography variant="body2">Press Ctrl+C to copy the selected text</Typography>
      )}
      {detailsOpen && (
        <Box
          component="pre"
          ref={detailsRef}
          data-testid="error-details"
          sx={{
            m: 0,
            p: 2,
            width: '100%',
            maxWidth: 900,
            maxHeight: '60vh',
            boxSizing: 'border-box',
            overflow: 'auto',
            whiteSpace: 'pre-wrap',
            overflowWrap: 'anywhere',
            fontFamily: 'monospace',
            fontSize: '12px',
            color: 'text.primary',
            bgcolor: 'background.paper',
            border: 1,
            borderColor: 'divider',
            borderRadius: 1,
          }}
        >
          {details}
        </Box>
      )}
    </Box>
  );
};
