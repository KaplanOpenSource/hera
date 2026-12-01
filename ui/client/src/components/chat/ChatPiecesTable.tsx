import { Table, TableBody, TableCell, TableHead, TableRow } from '@mui/material';
import { RagChunk } from '../../api/ServerApi';

// The doc pieces the RAG found, one row each.
export const ChatPiecesTable = ({
  chunks,
}: {
  chunks: RagChunk[],
}) => {
  return (
    <Table size="small" stickyHeader>
      <TableHead>
        <TableRow>
          <TableCell>Score</TableCell>
          <TableCell>Source</TableCell>
          <TableCell>Section</TableCell>
          <TableCell>Type</TableCell>
          <TableCell>Excerpt</TableCell>
        </TableRow>
      </TableHead>
      <TableBody>
        {chunks.map((chunk, index) => (
          <TableRow key={index} sx={{ verticalAlign: 'top' }}>
            <TableCell>{chunk.score.toFixed(3)}</TableCell>
            <TableCell sx={{ wordBreak: 'break-all' }}>{chunk.source}</TableCell>
            <TableCell>{chunk.section}</TableCell>
            <TableCell>{chunk.chunk_type}</TableCell>
            <TableCell sx={{ whiteSpace: 'pre-wrap' }}>{chunk.excerpt}</TableCell>
          </TableRow>
        ))}
      </TableBody>
    </Table>
  );
};
